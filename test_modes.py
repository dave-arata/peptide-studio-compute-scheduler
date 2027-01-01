"""Small local normal-mode regression suite. No queue or network access."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import studio_modes as task


SOURCE = Path(__file__).resolve().parent / 'molecule-examples' / '1UBQ.pdb'


def atom(index, xyz, chain='A', insertion='', altloc=''):
    return (f'ATOM  {index:5d}  CA {altloc:1}ALA {chain:1}{index:4d}{insertion:1}   '
            + ''.join(f'{x:8.3f}' for x in xyz) + '  1.00  0.00           C\n')


def trace(xyz):
    return ''.join(atom(i+1, p) for i, p in enumerate(xyz)).encode()


TETRA = [(0, 0, 0), (3, 0, 0), (0, 4, 0), (0, 0, 3)]


class ModeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = SOURCE.read_bytes()
        cls.report = task.calculate(cls.raw)

    def test_ubiquitin_input_and_spectrum(self):
        r = task.verify(self.report)
        self.assertEqual((len(r['sites']), r['contacts'], r['components'], r['zeroModes']), (76, 850, 1, 6))
        self.assertEqual(r['digest'], hashlib.sha256(self.raw).hexdigest())
        self.assertEqual(r['sites'][0], dict(name='MET', chain='A', position='1'))
        self.assertEqual(len(r['modes']), 6)
        self.assertAlmostEqual(r['modes'][0]['eigenvalue'], 0.0259322689833, places=9)
        self.assertNotIn('HEADER', r['pdb'])
        self.assertNotIn('HETATM', r['pdb'])

    def test_independent_directional_energy_and_rigid_motion_checks(self):
        r = self.report
        coords = np.array([[float(line[k:k+8]) for k in (30, 38, 46)]
                           for line in self.raw.decode().splitlines()
                           if line.startswith('ATOM  ') and line[12:16].strip() == 'CA'])
        i, j = np.triu_indices(len(coords), k=1)
        diff = coords[i] - coords[j]
        d2 = (diff**2).sum(axis=1)
        vectors = []
        for mode in r['modes']:
            a = np.asarray(mode['vector'])
            self.assertGreater(a.flat[np.argmax(np.abs(a))], 0)
            np.testing.assert_allclose(a.sum(axis=0), 0, atol=1e-9)
            np.testing.assert_allclose(np.cross(coords, a).sum(axis=0), 0, atol=1e-8)
            energy = ((diff*(a[i]-a[j])).sum(axis=1)**2 / d2)[d2 <= r['cutoff']**2].sum()
            self.assertAlmostEqual(energy / len(coords), mode['eigenvalue'], places=9)
            vectors.append(a.ravel())
        mat = np.asarray(vectors)
        np.testing.assert_allclose(mat @ mat.T / len(coords), np.eye(len(mat)), atol=1e-9)

    def test_separate_components_and_short_network(self):
        raw = trace(TETRA + [(x+50, y, z) for x, y, z in TETRA])
        r = task.verify(task.calculate(raw, count=20))
        self.assertEqual((r['components'], r['zeroModes'], len(r['modes'])), (2, 12, 12))
        self.assertIn('disconnected', ' '.join(r['warnings']))
        self.assertIn('TER\nATOM', r['pdb'])
        sparse = task.verify(task.calculate(trace([(3*i, 0, 0) for i in range(14)]), cutoff=6))
        self.assertEqual(sparse['zeroModes'], 29)
        self.assertIn('underconstrained', ' '.join(sparse['warnings']))

    def test_author_position_chain_model_and_ter(self):
        raw = ('MODEL        1\n' + atom(1, TETRA[0], chain='') + atom(1, TETRA[1], chain='', insertion='A')
               + 'TER\n' + atom(1, TETRA[2], chain='B') + atom(2, TETRA[3], chain='B')
               + 'ENDMDL\nMODEL        2\n' + atom(1, TETRA[0]) + 'ENDMDL\n').encode()
        r = task.verify(task.calculate(raw))
        self.assertEqual([(s['chain'], s['position']) for s in r['sites']],
                         [('', '1'), ('', '1A'), ('B', '1'), ('B', '2')])
        self.assertEqual(r['contacts'], 6)
        self.assertIn('first coordinate model', ' '.join(r['warnings']))

    def test_invalid_network_or_setting_rejected(self):
        raw = trace(TETRA)
        for invalid in [trace(TETRA[:3]), trace(TETRA+[TETRA[0]]), raw + raw,
                        trace([(x*20, y*20, z*20) for x, y, z in TETRA]),
                        raw + atom(5, (1, 2, 3), altloc='A').encode(),
                        raw.replace(b'0.000', b'  nan'), raw.replace(b'  1.00  ', b'  0.00  '),
                        trace([(i, 1, 1) for i in range(1001)])]:
            with self.assertRaises(ValueError):
                task.calculate(invalid)
        for cutoff, count in ((0, 1), (6, 0), (12, 21), (21, 4), (float('nan'), 1), (12, True)):
            with self.assertRaises(ValueError):
                task.calculate(raw, cutoff, count)

    def test_malformed_result_detection(self):
        for change in [lambda r: r['modes'][0]['vector'].pop(),
                       lambda r: r['modes'][0]['vector'][0].__setitem__(1, float('nan')),
                       lambda r: r['modes'][1].update(eigenvalue=-1),
                       lambda r: r['sites'][0].update(position='2'),
                       lambda r: r.update(zeroModes=0), lambda r: r.update(kind='helicity')]:
            r = copy.deepcopy(self.report)
            change(r)
            with self.assertRaises(ValueError):
                task.verify(r)

    def test_scheduler_output_and_immutable_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            source = folder / 'temporary.pdb'
            source.write_bytes(self.raw)
            spec, = task.specs()
            self.assertEqual(spec['resource'], 'cpu')
            params = dict(peptide=str(source), count=8, cutoff=13)
            task.validate(spec['id'], params)
            task.run(spec['id'], params, folder / 'output')
            r = task.verify(json.loads((folder / 'output' / task.RESULT).read_bytes()))
            self.assertEqual(len(r['modes']), 8)
            self.assertEqual(source.read_bytes(), self.raw)
            self.assertNotIn('temporary.pdb', str(r))

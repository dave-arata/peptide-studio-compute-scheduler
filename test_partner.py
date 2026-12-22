"""Offline geometric checks. Use --benchmark PATH/1FDL.pdb for the example."""
import hashlib
import json
import math
from pathlib import Path
import sys
import unittest

import studio_partner as engine


def _fixture(offset=5., insertion=''):
    lines = []
    for chain, dy in [('A', 0.), ('B', offset)]:
        for i in range(1, 4):
            for atom, x, y, z in [('N', -1., 0., .2), ('CA', 0., .9, .1),
                                  ('C', 1.4, .4, -.2), ('O', 1.6, -.7, -.3)]:
                key = insertion if i == 1 else ''
                lines.append(f'ATOM  {len(lines)+1:5d} {(" "+atom):4s} GLY {chain}{i:4d}{key:1s}   '
                             f'{x+3.8*i:8.3f}{y+dy:8.3f}{z:8.3f}  1.00  0.00          {atom[0]:>2s}')
        lines.append('TER')
    return '\n'.join(lines+['END', ''])


PDB = _fixture()
PARAMS = dict(fixed=['A'], mobile=['B'], mode='local', seed=42, samples=16, modes=3, kind='protein')


class Validation(unittest.TestCase):
    def test_selection(self):
        engine.validate(PARAMS, PDB)
        for change in (dict(kind='other'), dict(fixed=['A', 'A']), dict(mobile=[]),
                       dict(mobile=['A']), dict(fixed=['Z']), dict(modes=False), dict(seed=0),
                       dict(mode='guided'), dict(fixedSites=['B:1']), dict(samples=4097),
                       dict(mobileSites=['B:2', 'B:2']), dict(extra=1),
                       dict(restraints=[dict(fixed='A:1', mobile='B:3', distance=math.nan)])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                engine.validate(dict(PARAMS, **change), PDB)
        engine.validate(dict(PARAMS, fixedSites=['A:1A']), _fixture(insertion='A'))
        with self.assertRaises(ValueError):
            engine.validate(dict(PARAMS, fixedSites=['A:1']), _fixture(insertion='A'))

    def test_invalid_topology(self):
        for text in (PDB+'CONECT    1   14\n', PDB.replace('1.00', '0.00', 1),
                     PDB.replace(' CA ', ' N  ', 1), PDB.replace(' GLY ', ' MSE ', 1),
                     PDB+'SSBOND   3 CYS A    1    CYS B    1\n', PDB[PDB.index('\n'):],
                     PDB.replace(' GLY ', 'AGLY ', 1), PDB.replace('   2.800', '     nan', 1)):
            with self.subTest(text=text[:70]), self.assertRaises(ValueError):
                engine.validate(PARAMS, text)


class Search(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import numpy as np
            import scipy
        except ImportError as exc:
            raise unittest.SkipTest('Requires the full Scheduler installation.') from exc
        cls.np = np

    def test_recovery(self):
        np = self.np
        params = dict(PARAMS, mode='recovery', kind='antibody')
        data = engine.run(PDB, params)
        self.assertEqual(data, engine.run(PDB, params))
        json.dumps(data, allow_nan=False)
        fixed, mobile, _ = engine._prepare(params, PDB)
        xyz = np.array(mobile.coordinates)
        target = np.array(fixed.coordinates)
        def measure(moved):
            distances = np.linalg.norm(target[:, None, :]-moved[None, :, :], axis=-1)
            return {(fixed.residues[i], mobile.residues[j]) for i,j in zip(*np.where(distances <= 5))}, int((distances < 2.2).sum())
        reference, _ = measure(xyz)
        self.assertTrue(reference)
        self.assertGreater(data['start']['rmsd'], 4.)
        self.assertGreaterEqual(len(data['poses']), 1)
        previous = []
        score = math.inf
        for trial in [data['start'], *data['poses']]:
            r = np.asarray(trial['rotation'])
            np.testing.assert_allclose(r @ r.T, np.eye(3), atol=1.e-9)
            self.assertAlmostEqual(np.linalg.det(r), 1.)
            moved = xyz @ r.T + trial['translation']
            contacts, clashes = measure(moved)
            self.assertAlmostEqual(trial['fnat'], len(reference & contacts)/len(reference))
            self.assertEqual(trial['contacts'], len(contacts))
            self.assertEqual(trial['clashes'], clashes)
            def rms(a, b):
                return math.sqrt(((a[mobile.ca]-b[mobile.ca])**2).sum()/len(mobile.ca))
            self.assertAlmostEqual(trial['rmsd'], rms(xyz, moved))
            if 'rank' in trial:
                self.assertLessEqual(trial['score'], score)
                score = trial['score']
                self.assertTrue(all(rms(other, moved) >= .999999 for other in previous))
                previous.append(moved)

    def test_soft_restraints_and_remote_patch(self):
        p = dict(PARAMS, mode='guided', fixedSites=['A:3'], mobileSites=['B:2', 'B:1'],
                 kind='peptide', restraints=[dict(fixed='A:3', mobile='B:1', distance=5)])
        placed = engine.run(_fixture(80.), p)
        self.assertEqual(placed['referenceContacts'], 0)
        best = placed['poses'][0]
        self.assertIsNone(best['fnat'])
        self.assertGreater(best['contacts'], 0)
        self.assertEqual(best['violations'], int(best['restraints'][0]['distance'] > 5.))
        self.assertAlmostEqual(placed['start']['restraints'][0]['distance'],
                               min(math.dist(i, j) for i in engine._prepare(p, _fixture(80.))[0].coordinates[-4:]
                                   for j in engine._prepare(p, _fixture(80.))[1].coordinates[:4]))

    def test_progress_pause_and_local(self):
        events = []
        self.assertIsNone(engine.run(PDB, PARAMS, lambda *x: events.append(x), lambda: len(events)>3))
        events.clear()
        placed = engine.run(PDB, PARAMS, lambda *x: events.append(x))
        self.assertEqual(events[-1][0], events[-1][1])
        self.assertAlmostEqual(placed['start']['rmsd'], 0.)
        with self.assertRaisesRegex(ValueError, 'No partner contacts'):
            engine.run(_fixture(100.), PARAMS)


def benchmark(path):
    import numpy
    import scipy
    text = Path(path).read_text(encoding='ascii')
    print('Python', sys.version.split()[0], 'numpy', numpy.__version__, 'scipy', scipy.__version__)
    print('1FDL SHA-256 (LF)', hashlib.sha256(text.encode('ascii')).hexdigest())
    print('Seed | start RMSD | rank 1 RMSD | best RMSD of 5 | top contacts retained | top clashes')
    for seed in (123, 234, 345, 456, 567):
        p = dict(kind='antibody', fixed=['H','L'], mobile=['Y'], mode='recovery',
                 samples=128, seed=seed, modes=5)
        data = engine.run(text, p)
        best = data['poses'][0]
        print(seed, round(data['start']['rmsd'], 3), round(best['rmsd'], 3),
              round(min(item['rmsd'] for item in data['poses']), 3),
              f"{best['fnat']:.3f}", best['clashes'], sep=' | ')


if __name__ == '__main__':
    if sys.argv[1:2] == ['--benchmark']:
        benchmark(sys.argv[2])
    else:
        unittest.main()

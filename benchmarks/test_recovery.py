"""Offline tests. Run in the docking environment, no workers or network."""
import itertools
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

try:
    import numpy as np
    from rdkit import Chem
except ModuleNotFoundError as error:
    if __name__ == '__main__':
        raise SystemExit('Run these checks with the docking environment Python.') from error
    raise unittest.SkipTest('Optional docking tools required.') from error

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import evaluate
import recover
import studio_pose


def block(smiles='CCC', coords=((1, 1, 1), (0, 0, 0), (-1, -1, 1))):
    mol = Chem.MolFromSmiles(smiles)
    conf = Chem.Conformer(len(coords))
    for i, p in enumerate(coords):
        conf.SetAtomPosition(i, tuple(map(float, p)))
    conf.Set3D(True)
    mol.AddConformer(conf)
    return Chem.MolToMolBlock(mol)


class PoseTests(unittest.TestCase):
    def test_symmetry_no_superposition(self):
        ref = block()
        matcher = studio_pose.comparator(ref)
        xyz = Chem.MolFromMolBlock(ref).GetConformer().GetPositions()
        self.assertAlmostEqual(matcher(block(coords=xyz[::-1])), 0)
        self.assertAlmostEqual(matcher(block(coords=xyz[::-1]+[3, 4, 0])), 5)
        self.assertAlmostEqual(studio_pose.symmetry_rmsd(ref, ref), 0)

    def test_atom_labels_and_charges(self):
        xyz = Chem.MolFromMolBlock(block()).GetConformer().GetPositions()
        for label in ['[13CH3]CC', '[NH3+]CC']:
            with self.subTest(label=label):
                self.assertGreater(studio_pose.symmetry_rmsd(block(label), block(label, xyz[::-1])), 2)
        with self.assertRaises(ValueError):
            studio_pose.symmetry_rmsd(block('CCO'), block('OCC'))
        with self.assertRaises(ValueError):
            studio_pose.symmetry_rmsd(block('CCO'), block('C=CO'))

    def test_incomplete_or_unsupported(self):
        for bad in ('', block('CC.C'), block()+'$$$$', (recover.DATA/'4LRG-input.mol').read_text()):
            with self.assertRaises(ValueError):
                studio_pose.comparator(bad)
        with patch.object(studio_pose, 'MAX_MAPS', 1), self.assertRaisesRegex(ValueError, 'incomplete'):
            studio_pose.comparator(block())

    def test_chirality_inversion(self):
        xyz = np.array([[0, 0, 0], [1, 1, 1], [-1, -1, 1], [-1, 1, -1], [1, -1, -1]])
        with self.assertRaisesRegex(ValueError, 'stereochemistry'):
            studio_pose.symmetry_rmsd(block('C(F)(Cl)(Br)I', xyz), block('C(F)(Cl)(Br)I', -xyz))


class PanelTests(unittest.TestCase):
    def test_identical_graph_no_reference_leak(self):
        recover.verify_inputs()
        with tempfile.TemporaryDirectory() as td:
            copy = Path(td)
            for path in recover.DATA.glob('*'):
                if path.suffix == '.pdb' or path.name.endswith('-input.mol'):
                    (copy/path.name).write_bytes(path.read_bytes())
            for r, l in itertools.product(recover.IDS, repeat=2):
                ref = Chem.MolFromMolFile(str(recover.DATA/(l+'-reference.mol')))
                with patch.object(recover, 'DATA', copy):
                    request = recover.submit(r, l)
                data = request['settings']
                mol = Chem.MolFromMolBlock(data['ligand'])
                self.assertEqual(Chem.MolToSmiles(ref), Chem.MolToSmiles(mol))
                self.assertTrue(ref.GetConformer().Is3D())
                self.assertFalse(mol.GetConformer().Is3D())
                self.assertNotIn('HETATM', request['pdb'])
                self.assertFalse(data['reference'])
                self.assertEqual(data['geometry'], 'generate')
                self.assertEqual(data['center'], recover.submit(r, r)['settings']['center'])

    def test_receptor_fit_round_trip(self):
        x = np.array([10, 20, 30], dtype=float)
        for r, l in itertools.product(recover.IDS, repeat=2):
            a, b = [(recover.DATA/(entry+'.pdb')).read_text() for entry in (r, l)]
            ab, t, error = evaluate.protein_fit(a, b)
            ba, u, _ = evaluate.protein_fit(b, a)
            self.assertAlmostEqual(float(np.linalg.det(ab)), 1)
            self.assertTrue(np.allclose((x @ ab + t) @ ba + u, x))
            self.assertLess(error, 1.0)
            self.assertEqual(error < 1e-6, r == l)
            with self.assertRaises(ValueError):
                evaluate.protein_fit(a, b.replace(' CA ', ' XX ', 1))

    def test_protein_fit_transfers_the_known_frame(self):
        pdb = (recover.DATA/'4BJX.pdb').read_text()
        transformed = []
        for ln in pdb.splitlines():
            if ln.startswith('ATOM  '):
                x, y, z = [float(ln[i:i+8]) for i in (30, 38, 46)]
                transformed.append(ln[:30] + f'{-y+5:8.3f}{x+8:8.3f}{z-3:8.3f}' + ln[54:])
        rotation, shift, rmsd = evaluate.protein_fit(pdb, '\n'.join(transformed))
        self.assertLess(rmsd, 1e-10)
        self.assertTrue(np.allclose(np.array([1, 2, 3]) @ rotation + shift, [3, 9, 0]))

    def test_missing_seed_and_reference_threshold(self):
        ref, _ = evaluate.reference('4LRG', '4LRG')
        result = dict(receptor='4LRG', ligand='4LRG', center=recover.submit('4LRG', '4LRG')['settings']['center'],
                      poses=[dict(seed=127, rank=1, mol=ref, score=-1)])
        with self.assertRaises(ValueError):
            evaluate.measure(result)
        result['poses'].append(dict(seed=811, rank=1, mol=ref, score=-1))
        poses, searches = evaluate.measure(result)
        self.assertEqual(sum(p['recovered'] for p in poses), 2)
        self.assertEqual(sum(s['rank1_hit'] for s in searches), 2)

    def test_recompute_published_measurements(self):
        folder = HERE/'results'
        self.assertEqual(evaluate.protocol(folder), json.loads((folder/'protocol.json').read_bytes()))
        rows, searches = evaluate.report(folder)
        self.assertEqual(len(searches), len(recover.IDS)**2 * len(recover.SETTINGS['seeds']))
        self.assertTrue(all(0 <= p['symmetry_A'] <= p['ordered_A'] for p in rows))
        self.assertEqual(evaluate.table(rows), (folder/'poses.csv').read_bytes())
        self.assertEqual(evaluate.table(searches), (folder/'searches.csv').read_bytes())
        control = evaluate.paired(folder)
        self.assertEqual(evaluate.table(control), (folder/'paired.csv').read_bytes())
        self.assertTrue(any(c['rank1_max_atom_shift_A'] > 0.01 for c in control))


if __name__ == '__main__':
    unittest.main()

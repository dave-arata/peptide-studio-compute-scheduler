"""Check paired controls, diagnostic geometry and the complete archived panel offline."""
from pathlib import Path
import json
import sys
import unittest

try:
    import numpy as np
    from rdkit import Chem
except ImportError as exc:
    raise unittest.SkipTest('Use the optional docking environment') from exc

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cdk2_diagnosis as dx


class PairedTests(unittest.TestCase):
    def test_only_one_factor_changes_per_arm(self):
        baseline = dx.panel.requests_for_panel()
        for arm in dx.ARMS:
            controls = dx.requests_for_control(arm)
            self.assertEqual(len(controls), 4)
            for base, experimental in zip(baseline, controls):
                s = experimental['settings']
                self.assertFalse(s['reference'])
                if arm == 'effort':
                    self.assertEqual(s['exhaustiveness'], 8)
                    s['exhaustiveness'] = 2
                else:
                    self.assertEqual(s['geometry'], 'keep')
                    src = Chem.MolFromMolFile(str(dx.panel.DATA/(s['name']+'-reference.mol')))
                    mol = Chem.MolFromMolBlock(s['ligand'])
                    self.assertEqual(Chem.MolToSmiles(src), Chem.MolToSmiles(mol))
                    xyz, moved = [m.GetConformer().GetPositions() for m in (src, mol)]
                    self.assertLess(dx.ligand_fit(xyz, moved), .0001)
                    self.assertLess(np.linalg.norm(moved.mean(0)), .0001)
                    self.assertGreater(np.linalg.norm(xyz.mean(0)), 10)
                    s.update(geometry='generate', ligand=base['settings']['ligand'])
                self.assertEqual(experimental, base)
        with self.assertRaises(ValueError):
            dx.requests_for_control('unexpected')

    def test_direction_is_not_shape_or_recovery(self):
        crystal = Chem.MolFromMolFile(str(dx.panel.DATA/'1E1X-reference.mol'))
        reference = Chem.MolToMolBlock(crystal)
        pdb = (dx.panel.DATA/'1E1X.pdb').read_text()
        self.assertEqual(dx.geometry(reference, reference, pdb), (0., 0., 2))
        conf = crystal.GetConformer()
        xyz = conf.GetPositions()
        # A proper rotation about an axis normal to the ligand direction.
        axis = xyz[4:10].mean(0) - xyz[[0,1,10,13,15,16]].mean(0)
        normal = np.cross(axis, [1,0,0])
        normal /= np.linalg.norm(normal)
        far = xyz @ (2*np.outer(normal, normal)-np.eye(3)) + 100
        for i, point in enumerate(far):
            conf.SetAtomPosition(i, point)
        block = Chem.MolToMolBlock(crystal)
        theta, fit, hinge = dx.geometry(reference, block, pdb)
        self.assertAlmostEqual(theta, 180, places=2)
        self.assertLess(fit, .0001)
        self.assertEqual(hinge, 0)
        self.assertGreater(dx.evaluate.comparator(reference)(block), 100)
        with self.assertRaises(ValueError):
            dx.angle(axis, np.zeros(3))

    def test_local_controls_keep_coordinates_and_reject_changed_input(self):
        engine = json.loads((dx.panel.HERE/'results/1E1V-1E1V.json').read_bytes())['engine']
        for job in dx.local_controls():
            raw = (dx.HERE/'local'/(job['pair']+'.json')).read_bytes()
            records = dx.verify_local(job, raw, engine)
            self.assertEqual(set(records), {'127','811','reference'})
            self.assertLess(records['reference']['local_A'], 2)
            for seed in ('127','811'):
                self.assertLess(records[seed]['local_only'], records['reference']['local_only'])
                self.assertGreater(records[seed]['local_A'], 6)
            with self.assertRaises(ValueError):
                dx.verify_local(dict(job, center=[0,0,0]), raw, engine)

    def test_archived_measurements(self):
        rows = dx.audit(dx.HERE)
        self.assertEqual(len(rows), 24)
        self.assertEqual(len({(r['arm'], r['receptor'], r['ligand'], r['seed']) for r in rows}), 24)
        initial = [r for r in rows if r['arm'] == 'baseline']
        self.assertEqual(sum(r['poses'] for r in initial), 69)
        for row in initial:
            self.assertGreater(row['rank1Angle'], 150)
            self.assertEqual(row['hinge'], 0)
            self.assertIsNone(row['firstHit'])
        expanded = [r for r in rows if r['arm'] == 'effort']
        recovered = [r for r in expanded if r['firstHit']]
        self.assertEqual(sorted(r['firstHit'] for r in recovered), [4,4,4,5,5,6,8])
        self.assertTrue(all(r['bestHinge'] == 2 and r['bestAngle'] < 14 for r in recovered))
        for row in rows:
            self.assertIn(row['bestRank'], range(1, row['poses']+1))
            self.assertLessEqual(row['best_A'], row['rank1_A'])
            ref, _ = dx.evaluate.reference(row['receptor'], row['ligand'], dx.panel.DATA, dx.panel.SITES)
            value = dx.evaluate.comparator(ref)(row['bestMol'])
            self.assertAlmostEqual(value, row['best_A'], places=5)
            self.assertEqual(value <= 2, row['firstHit'] is not None)


if __name__ == '__main__':
    unittest.main()

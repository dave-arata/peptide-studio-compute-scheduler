"""Reference, pose and split checks. Full docking runs separately through Scheduler."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import studio_geometry_study as g


class TestGeometryStudy(unittest.TestCase):
    def setUp(self):
        self.panel=g.protocol()
        self.report=json.loads((g.STUDY/'results.json').read_bytes())

    def test_accounting(self):
        g.verify(self.report)
        rows=self.report['rows']
        self.assertEqual(len(rows),5)
        self.assertEqual(g.independence(self.panel,g.material(self.panel)),self.report['similarities'])
        attempts=[a for c in rows for a in c['attempts']]
        self.assertEqual(len(attempts),15)
        self.assertEqual([sum(t['arms'][m]['poses'][0]['symmetry']<=2 for t in attempts)
                          for m in g.ARMS],[0,0,2,4,5,5])
        self.assertEqual(sum(a['stats']['selected'] for a in attempts),61)
        self.assertEqual(sum(a['stats']['converged'] for a in attempts),360)

    def test_no_rigid_refit_for_pose_rmsd(self):
        x=[[0,0,0],[1,0,0],[0,2,0]]
        y=[x[1],x[0],x[2]]
        maps=[(0,1,2),(1,0,2)]
        named,corrected=g.deviations(x,y,maps)
        self.assertGreater(named,0)
        self.assertEqual(corrected,0)
        moved=[[i+7,j,k] for i,j,k in x]
        self.assertAlmostEqual(g.deviations(x,moved,maps)[1],7.)
        self.assertAlmostEqual(g.aligned_rms(x,moved,maps),0.)

    def test_consensus_does_not_mix_energies(self):
        def inputs(scale):
            return {k:dict(poses=[dict(xyz=[[v,0,0]],score=scale*(40-i),id=i+1) for i,v in enumerate(a)])
                    for k,a in zip(('ensemble','vina','vinardo'),((9,1),(1,9),(1,12)))}
        a=g.consensus(inputs(1),[(0,)])
        self.assertEqual(a,g.consensus(inputs(1000),[(0,)]))
        self.assertEqual(a['poses'][0]['xyz'],[[1,0,0]])

    def test_manifest_before_references(self):
        with tempfile.TemporaryDirectory() as tmp,patch.object(g,'material',side_effect=AssertionError('Early reference read')):
            d=Path(tmp)
            (d/'predictions.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'manifest'):
                g.evaluate(self.panel,{},d,'0'*64)

    def test_prior_exposure(self):
        data=g.material(self.panel)
        self.panel['cases'][0]['inputs'][0]='2DRI'
        with self.assertRaises(ValueError):
            g.independence(self.panel,data)

    def test_incomplete_run_cannot_disappear(self):
        attempts=self.report['rows'][1]['attempts']
        x=attempts[0]['arms']['vina']
        x.update(poses=[],failure='Engine unavailable')
        g.verify(self.report)
        attempts.pop(0)
        with self.assertRaises(ValueError):
            g.verify(self.report)

    @unittest.skipUnless(importlib.util.find_spec('rdkit'),'Use the docking environment to check conformers')
    def test_no_input_pose_reused(self):
        from rdkit import Chem
        src=g.material(self.panel)['1BRP']
        mol=Chem.MolFromMolBlock(src['mol'])
        self.assertEqual(len(g.symmetry(mol)),2)
        conf,first,stats=g.conformers(mol,149)
        mol.RemoveAllConformers()
        repeated,_,_=g.conformers(mol,149)
        self.assertEqual(conf,repeated)
        self.assertTrue(1<=len(conf)<=5)
        self.assertEqual(first.GetNumConformers(),1)
        self.assertLessEqual(stats['converged'],24)

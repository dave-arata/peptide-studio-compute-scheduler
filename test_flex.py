"""Offline side-chain map checks. test_ligand.py --flex exercises the CPU worker."""
from pathlib import Path
import tempfile
import unittest
import studio_flex as flex
import studio_screening as screen

RIGID="""ATOM      1  C   VAL A   2       1.530   0.000   0.000  1.00  0.00    +0.243 C
ATOM      2  O   VAL A   2       2.500   0.000   0.000  1.00  0.00    -0.273 OA
ATOM      3  N   VAL A   2       0.000  -1.450   0.000  1.00  0.00    -0.342 N
"""
MOVING="""BEGIN_RES VAL A 2
ROOT
ATOM      1  CA  VAL A   2       0.000   0.000   0.000  1.00  0.00    +0.172 C
ENDROOT
BRANCH   1   2
ATOM      2  CB  VAL A   2       0.000   0.000   1.500  1.00  0.00    +0.038 C
ATOM      3  CG1 VAL A   2       1.400   0.000   2.000  1.00  0.00    -0.015 C
ATOM      4  CG2 VAL A   2      -1.400   0.000   2.000  1.00  0.00    +0.007 C
ENDBRANCH   1   2
END_RES VAL A 2
"""
LIGAND='ATOM      1  C   LIG B   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n'


class FlexTest(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.rigid=self.root/'rigid.pdbqt'
        self.flex=self.root/flex.FILENAME
        self.rigid.write_text(RIGID)
        self.flex.write_text(MOVING)
        self.center=[0]*3
        self.size=[8]*3
        self.settings=dict(center=self.center,size=self.size,chains=['A'],flex=['A:2'])

    def test_pdb_sites(self):
        flex.validate(self.settings)
        for selected in [True,'A:2',['B:2'],['A:2','A:2'],['A:2A'],['A:0'],['A:1']*5,['A:2\n']]:
            with self.subTest(selected=selected),self.assertRaises(ValueError):
                flex.validate(dict(self.settings,flex=selected))
        self.assertEqual(len(flex.sites(self.settings,MOVING)),4)
        for raw in ['',MOVING.replace('VAL','CYS'),MOVING.replace('A   2','B   2'),
                    MOVING.replace('1.400','5.000')]:
            with self.assertRaises(ValueError):
                flex.sites(self.settings,raw)

    def test_paired_inputs(self):
        prepared=flex.prepare(self.rigid,self.flex,self.center,self.size)
        self.assertEqual(len(prepared),4)
        with self.assertRaisesRegex(ValueError,'changed'):
            flex.staged(self.root,{'flex_sha256':'wrong'})
        for bad in [RIGID.replace('1.530','7.000'),RIGID.replace('VAL','LEU'),RIGID+MOVING]:
            self.rigid.write_text(bad)
            with self.assertRaises(ValueError):
                flex.prepare(self.rigid,self.flex,self.center,self.size)

    def test_altered_atom_or_anchor(self):
        prepared=flex.parse(MOVING)
        for bad in [MOVING.replace('CG2','CG1'),MOVING.replace('CG1','CD1'),
                    MOVING.replace('1.500','1.700'),MOVING.replace('1.400','  nan'),
                    MOVING.replace('END_RES VAL A 2',''),MOVING.replace('VAL A 2','VAL A 3')]:
            with self.assertRaises(ValueError):
                flex.positions(bad,prepared)
        positions=flex.positions(MOVING,prepared)
        self.assertEqual([p['name'] for p in positions],['CB','CG1','CG2'])

    def test_ligand_comparison_excludes_flexible_atoms(self):
        raw='MODEL 1\nREMARK VINA RESULT: -1.5 0 0\n'+LIGAND+'\0\n'+MOVING+'ENDMDL\n'
        pose=self.root/'pose.pdbqt'
        pose.write_text(raw)
        row,=screen._poses(pose,screen._heavy(LIGAND),2.,flex.parse(MOVING))
        self.assertEqual(row['heavy_atom_rmsd_A'],0)
        with self.assertRaises(ValueError):
            list(screen._poses(pose,None,None))


if __name__=='__main__':
    unittest.main()

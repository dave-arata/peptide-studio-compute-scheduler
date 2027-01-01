"""Vina result and input identity checks, independent of a CLI installation."""
import unittest
from unittest.mock import patch
from types import SimpleNamespace
import studio_vina_compare as arm


def _atom(i, kind, x, atom='C', residue=1):
    return (f'ATOM  {i:5d} {atom:>4} ALA A{residue:4d}    {x:8.3f}{2.:8.3f}{3.:8.3f}'
            f'  1.00  0.00    +0.000 {kind}\n')


INDEX = 'REMARK INDEX MAP 2 1 3 2\nREMARK INDEX MAP 1 3\n'
PREPARED = INDEX + _atom(1, 'OA', 2) + _atom(2, 'HD', 3) + _atom(3, 'C', 1)
OUTPUT = ('MODEL 1\nREMARK VINA RESULT: -7.123 0.0 0.0\nROOT\n'
          + _atom(3, 'C', 11) + _atom(1, 'OA', 12) + _atom(2, 'HD', 13)
          + 'ENDROOT\nENDMDL\n')


class VinaComparison(unittest.TestCase):
    def setUp(self):
        self.index = arm._index(PREPARED, 2)

    def test_original_heavy_order_and_receptor_frame_preserved(self):
        pose = arm._parse(OUTPUT, self.index)[0]
        self.assertEqual(pose, dict(id=1, score=7.123, converged=None,
                                    xyz=[[11., 2., 3.], [12., 2., 3.]]))

    def test_missing_repeated_or_pseudo_atoms_cannot_be_mapped(self):
        for malformed in [PREPARED.replace('1 3\n', '1 1\n'), PREPARED.replace('2 1 3 2','2 1 3'),
                          PREPARED.replace('1 3\n','2 3\n'), PREPARED.replace(INDEX, ''),
                          PREPARED+_atom(4,'C',1)]:
            with self.subTest(malformed=malformed), self.assertRaises(ValueError):
                arm._index(malformed, 2)

    def test_reject_truncation_type_changes_and_nonfinite_scores(self):
        for malformed in [OUTPUT.replace('ENDMDL', ''), OUTPUT.replace('OA','NA'),
                          OUTPUT.replace('-7.123','nan'), OUTPUT.replace('MODEL 1','MODEL 2'),
                          OUTPUT.replace(_atom(1,'OA',12),''),
                          OUTPUT.replace('ENDMDL',_atom(3,'C',22)+'ENDMDL'),
                          OUTPUT.replace('11.000','   nan')]:
            with self.subTest(malformed=malformed), self.assertRaises(ValueError):
                arm._parse(malformed,self.index)

    def test_never_resort_or_promote_by_answer(self):
        both = OUTPUT+OUTPUT.replace('MODEL 1','MODEL 2').replace('-7.123','-6.123')
        self.assertEqual([p['score'] for p in arm._parse(both,self.index)], [7.123,6.123])
        with self.assertRaises(ValueError):
            arm._parse(both.replace('-6.123','-8.123'),self.index)

    def test_incomplete_residue_keeps_all_observed_atoms(self):
        pdb = ''.join(_atom(i,'C',i,residue=i)[:66]+'           C\n' for i in range(1,5))
        model = SimpleNamespace(monomers=range(4),get_ignored_monomers=lambda: {'A:4':None})
        output = ''.join(_atom(i,'C',i,residue=i) for i in range(1,4))
        mock = SimpleNamespace(
            ResidueChemTemplates=SimpleNamespace(create_from_defaults=lambda: None),
            MoleculePreparation=lambda:None, Polymer=SimpleNamespace(from_pdb_string=lambda *a,**k:model),
            PDBQTWriterLegacy=SimpleNamespace(write_from_polymer=lambda _: (output, {})))
        self.addCleanup(arm._receptor.cache_clear)
        with patch.dict('sys.modules', {'meeko':mock}):
            raw, ignored = arm._receptor(pdb)
            self.assertEqual(ignored, ['A:4'])
            self.assertEqual(arm._atoms(raw)[4],('C',[4.,2.,3.]))
            arm._receptor.cache_clear()
            output=output.replace('1.000','8.000')
            with self.assertRaisesRegex(ValueError,'changed heavy-atom'):
                arm._receptor(pdb)
            model.monomers=range(3)
            with self.assertRaisesRegex(ValueError,'coverage'):
                arm._receptor(pdb)


if __name__ == '__main__':
    unittest.main()

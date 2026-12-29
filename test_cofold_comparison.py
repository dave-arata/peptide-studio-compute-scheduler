"""Synthetic transformations of archived Vina poses. No inference is performed."""
from importlib import util
from pathlib import Path
import unittest
from unittest.mock import patch

import studio_state_study as study


@unittest.skipUnless(all(util.find_spec(p) for p in ('rdkit', 'numpy', 'gemmi')),
                     'Use the docking environment to check cofolded coordinates.')
class CofoldComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parent/'state-study/check_cofold.py'
        spec = util.spec_from_file_location('check_cofold', path)
        cls.check = util.module_from_spec(spec)
        spec.loader.exec_module(cls.check)
        cls.protocol = study.protocol()
        cls.data = study.material(cls.protocol)

    def fixture(self, case, offset=0.):
        code, ccd = case['code'], case['inputs'][1]
        src = self.data[code]
        lines = ['data_simulated', 'loop_']
        fields = ('label_asym_id label_comp_id label_seq_id label_atom_id type_symbol '
                  'Cartn_x Cartn_y Cartn_z label_alt_id pdbx_PDB_model_num')
        lines.extend('_atom_site.'+name for name in fields.split())
        ca = [line for line in src['pdb'].splitlines() if line[12:16].strip() == 'CA']
        for pos, line in enumerate(ca, 1):
            x,y,z = (float(line[i:i+8]) for i in (30,38,46))
            lines.append(f'A {line[17:20]} {pos} CA C {-y+4} {x-9} {z+5} . 1')
        seed, pool = next(self.check.available(code, self.protocol))
        key = list(pool)[-1]
        atoms = self.check.Chem.MolFromMolBlock(src['mol']).GetAtoms()
        for name, atom, (x,y,z) in reversed(list(zip(sorted(src['ligand']), atoms, pool[key], strict=True))):
            lines.append(f'B {ccd} . {name} {atom.GetSymbol()} {-y+4+offset} {x-9} {z+5} . 1')
        return ('\n'.join(lines)+'\n').encode(), key

    def test_all_four_transforms_and_unchanged_ranks(self):
        import json
        result = json.loads((study.STUDY/'results.json').read_bytes())
        for case in self.protocol['cases']:
            code = case['code']
            with self.subTest(target=code):
                raw, expected = self.fixture(case)
                report = self.check.compare('_'.join(case['inputs'][:2]), raw)
                self.assertEqual(report['code'], code)
                self.assertLess(report['receptorFitRmsd'], 1e-8)
                first = report['trials'][0]
                self.assertEqual(first['closestToCofold'], expected)
                self.assertLess(first['agreementRmsd'], 1e-8)
                self.assertAlmostEqual(report['cofoldExperimentalRmsd'],
                                       first['experimentalRmsd']['closestToCofold'])
                row = next(r for r in result['rows'] if r['code'] == code)
                for orig, trial in zip(row['attempts'], report['trials'], strict=True):
                    self.assertEqual(trial['vinaFirst'], orig['orders']['baseline'][0])
                    poses = {p['key']:p for s in orig['searches'].values() for p in s['poses']}
                    for key in ('vinaFirst', 'closestToCofold'):
                        self.assertAlmostEqual(poses[trial[key]]['symmetry'], trial['experimentalRmsd'][key])

    def test_no_independent_ligand_fit(self):
        case = self.protocol['cases'][0]
        raw, _ = self.fixture(case, 100.)
        report = self.check.compare(case['code'], raw)
        self.assertGreater(report['cofoldExperimentalRmsd'], 70.)
        self.assertGreater(report['trials'][0]['agreementRmsd'], 70.)

    def test_ambiguous_predictions_rejected_before_opening_answers(self):
        case = self.protocol['cases'][0]
        raw, _ = self.fixture(case)
        lines = raw.splitlines(keepends=True)
        invalid = [raw+lines[-1], b''.join(lines[:-1]),
                   raw.replace(b'CA C', b'CB C', 1),
                   raw.replace(b' . 1\n', b' A 1\n', 1),
                   raw.replace(b' . 1\n', b' . 2\n', 1),
                   raw.replace(b'\nB ', b'\nC ', 1),
                   raw.replace(b'\nA ', b'\nA XXX', 1),
                   raw.replace(b' '+case['inputs'][1].encode()+b' ', b' LIG ', 1),
                   b''.join(lines[:-1])+lines[-1].replace(b' . ', b' . XX', 1)]
        with patch.object(study, 'material', return_value=self.data) as material:
            for value in invalid:
                with self.assertRaises(ValueError):
                    self.check.compare(case['code'], value)
            self.assertTrue(all(len(call.args)==1 for call in material.call_args_list))


if __name__ == '__main__':
    unittest.main()

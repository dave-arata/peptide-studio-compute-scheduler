"""Synthetic controls for the paired cofold experiment. These fixtures do not measure accuracy."""
from importlib.util import find_spec
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import studio_boltz_panel as panel


def ledger():
    return {(code, arm): None for code in panel.CASES for arm in panel.ARMS}


class BoltzInputs(unittest.TestCase):
    def test_protocol_and_separation(self):
        p = panel.protocol()
        self.assertEqual((p['seed'],p['diffusionSamples'],p['samplingSteps'],p['recyclingSteps']), (149,1,200,3))
        with patch.object(panel, '_references', side_effect=AssertionError):
            for c in p['cases']:
                raw = panel.input_bytes(c['code'])
                self.assertEqual(panel.sha(raw),c['yaml'])
                self.assertIn(b'msa: empty',raw)
                self.assertNotIn(b'constraints',raw)
                self.assertNotIn(b'template',raw)
            incomplete = ledger()
            del incomplete['8Z3J','plain']
            with self.assertRaises(ValueError):
                panel.evaluate(incomplete)
            with self.assertRaises(ValueError):
                panel.input_bytes('../fake')

    def test_modified_data_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)/'panel'
            dest.mkdir()
            for fn in ['panel.json','references.json.gz'] + [k+'.yaml' for k in panel.CASES]:
                shutil.copyfile(panel.STUDY/fn,dest/fn)
            with patch.object(panel,'STUDY',dest):
                for file in ['references.json.gz','9ZU4.yaml','panel.json']:
                    original = (dest/file).read_bytes()
                    (dest/file).write_bytes(original.replace(b'149',b'151') if file=='panel.json' else b'invalid')
                    with self.assertRaises((ValueError,OSError)):
                        panel.evaluate(ledger())
                    (dest/file).write_bytes(original)

    def test_missing_predictions_remain_in_denominator(self):
        r = panel.evaluate(ledger())
        self.assertEqual(r['paired'],dict(both=0,lost=0,gained=0,neither=5))
        self.assertEqual(r['summary']['plain'],dict(n=5,hits=0,failed=5,mean=None))
        self.assertEqual(r['groups']['new']['potentials']['n'],2)
        self.assertEqual(r['groups']['transfer']['plain']['n'],3)
        json.dumps(r, allow_nan=False)


@unittest.skipUnless(find_spec('gemmi') and find_spec('numpy'), 'Use the docking environment.')
class BoltzGeometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.meta = {r['code']:r for r in panel.protocol()['cases']}
        cls.refs = panel._references(panel.protocol())

    def fixture(self, code, delta=0, symmetry=False):
        import gemmi
        ref, meta = self.refs[code], self.meta[code]
        seq = panel.input_bytes(code).decode().split('sequence: "')[1].split('"')[0]
        ca = {n:xyz for n,*xyz in ref['ca']}
        cols = 'label_asym_id label_atom_id label_comp_id label_seq_id type_symbol Cartn_x Cartn_y Cartn_z'
        lines = ['data_synthetic', 'loop_'] + ['_atom_site.'+field for field in cols.split()]
        for j, comp in enumerate(gemmi.expand_one_letter_sequence(seq,gemmi.ResidueKind.AA),1):
            x,y,z = ca.get(j,[j,j,j])
            lines.append(f'A CA {comp} {j} C {10-y} {2+x} {1+z}')
        comp = meta['ligand'] if meta['encoding']=='ccd' else 'LIG1'
        for i, name in enumerate(ref['names']):
            atom = ref['elements'][i]
            x,y,z = ref['ligand'][ref['maps'][-1][i] if symmetry else i]
            lines.append(f'B {name} {comp} . {atom} {10-y+delta} {2+x} {1+z}')
        return ('\n'.join(lines)+'\n').encode()

    def test_predictions_fit_only_the_protein(self):
        predictions = ledger()
        for code in panel.CASES:
            predictions[code,'plain'] = self.fixture(code,symmetry=True)
            predictions[code,'potentials'] = self.fixture(code,delta=3.)
        report = panel.evaluate(predictions)
        self.assertEqual(report['paired'],dict(both=0,lost=5,gained=0,neither=0))
        for row in report['rows']:
            one,two = (row['arms'][k] for k in panel.ARMS)
            self.assertAlmostEqual(one['fit'], 0.)
            self.assertAlmostEqual(one['rmsd'], 0.)
            self.assertAlmostEqual(two['rmsd'], 3.)
            self.assertEqual(one['bondFlags'],0)
        self.assertGreater(report['rows'][0]['arms']['plain']['named'],1)
        json.dumps(report, allow_nan=False)

    def test_malformed_predictions_fail_without_changing_other_cases(self):
        raw = self.fixture('8Z3J')
        for invalid in (raw.replace(b'B ',b'C '),raw.replace(b'R75',b'XHK'),
                        raw.replace(b' CA ',b' CB ',1),raw.rsplit(b'\n',2)[0],b'\x00',b'not cif',raw*2):
            jobs = ledger()
            jobs['8Z3J','plain'] = invalid
            jobs['8Z3J','potentials'] = raw
            r = panel.evaluate(jobs)
            self.assertEqual(r['summary']['plain']['failed'],5)
            self.assertEqual(r['paired']['gained'],1)
            self.assertEqual(r['rows'][0]['arms']['plain']['sha256'],panel.sha(invalid))


if __name__=='__main__':
    unittest.main()

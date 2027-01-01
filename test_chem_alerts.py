"""Offline, single-record inspector tests. No batch jobs."""
import importlib.util
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch


if importlib.util.find_spec('rdkit'):
    from rdkit import Chem
    if not importlib.util.find_spec('studio_chem_alerts'):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'designer'/'compute-engine'))
    import studio_chem_alerts as alerts


@unittest.skipUnless(importlib.util.find_spec('rdkit'), 'Optional RDKit environment required')
class Alerts(unittest.TestCase):
    def review(self, text='Oc1cccc(O)c1O', **options):
        r = alerts.handle(dict(text=text, **options))
        self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)
        self.assertEqual(len(set(row['id'] for row in r['rows'])), len(r['rows']))
        self.assertTrue(r['warnings'])
        self.assertIn('<svg', r['svg'])
        return r

    def test_catalog_names_counts_and_references(self):
        r = self.review()
        self.assertEqual([c['name'] for c in r['catalogs']], list(alerts.CATALOGS))
        self.assertTrue(all(c['available'] and c['count'] > 0 for c in r['catalogs']))
        self.assertTrue(any(row['catalog'] == 'PAINS' and 'Reference' not in row['name']
                            and 'Baell' in row['source'] for row in r['rows']))
        self.assertTrue(any(row['catalog'] == 'Functional groups' and row['smarts'] for row in r['rows']))
        for row in r['rows']:
            self.assertIn(r['rdkit'], row['version'])
            self.assertTrue(all(0 <= n < r['atoms'] for n in row['atoms']))
        self.assertFalse(r['limited'])

    def test_custom_atom_numbers_and_stereo_are_checked(self):
        custom = self.review('OCCO', catalogs=[], smarts='[#8]')
        self.assertEqual(custom['rows'][0]['atoms'], [0, 3])
        self.assertEqual(custom['rows'][0]['matches'], [[0], [3]])
        block = Chem.MolToMolBlock(Chem.MolFromSmiles('CCO'))
        self.assertEqual(self.review(block, catalogs=[], smarts='O')['rows'][0]['atoms'], [2])
        wrong = self.review('C[C@H](F)O', catalogs=[], smarts='C[C@@H](F)O')
        self.assertEqual(wrong['rows'], [])
        self.assertFalse(wrong['selected'])
        self.assertIn('safety', wrong['warnings'][0])

    def test_override_notes_preserve_hits_and_are_input_specific(self):
        settings = dict(catalogs=['Functional groups'], smarts='[c]')
        r = self.review(**settings)
        key = r['rows'][-1]['id']
        note = {key: 'Manually reviewed'}
        rerun = self.review(**settings, overrides=note, selected=key)
        self.assertEqual(rerun['selected'], key)
        self.assertEqual(rerun['rows'][-1]['override'], note[key])
        self.assertEqual(len(rerun['rows']), len(r['rows']))
        self.assertNotEqual(rerun['svg'], r['svg'])
        for options in ({'overrides': note}, {'selected': key}):
            with self.assertRaises(ValueError):
                alerts.handle(dict(text='CCO', **settings, **options))

    def test_nonempty_result_caps_are_explicit(self):
        r = self.review('C'*42, catalogs=[], smarts='C')
        self.assertTrue(r['limited'])
        self.assertTrue(r['rows'][0]['limited'])
        self.assertEqual(len(r['rows'][0]['matches']), 32)

    def test_unavailable_catalog_does_not_return_clean_bill(self):
        from rdkit.Chem import FilterCatalog
        with patch.object(FilterCatalog, 'GetFlattenedFunctionalGroupHierarchy', side_effect=RuntimeError()):
            r = self.review(catalogs=['Functional groups'])
        self.assertTrue(r['limited'])
        self.assertFalse(r['catalogs'][0]['available'])
        self.assertIn('unavailable', ' '.join(r['warnings']))

    def test_malformed_or_multiple_inputs_and_rule_limits(self):
        for options in [dict(text=''), dict(text='CCO\nC'), dict(text='C' * 513), dict(text='C*'), dict(catalogs=[]),
                        dict(catalogs=['Other']), dict(catalogs=['NIH', 'NIH']), dict(smarts='['),
                        dict(smarts='C label'), dict(smarts='C'*65), dict(smarts='C'*1025),
                        dict(overrides={'x':' '}), dict(overrides={'x':'x'*257}), dict(selected='stale')]:
            with self.subTest(options=options):
                with self.assertRaises(ValueError):
                    alerts.handle({'text':'CCO', **options})


if __name__ == '__main__':
    unittest.main()

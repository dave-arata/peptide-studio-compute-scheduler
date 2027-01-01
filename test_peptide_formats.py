"""Offline import and stereo-preservation tests, using local in-memory examples."""
import importlib.util
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch


if importlib.util.find_spec('rdkit'):
    from rdkit import Chem
    if not importlib.util.find_spec('studio_peptide_formats'):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'designer'/'compute-engine'))
    import studio_peptide_formats as formats


@unittest.skipUnless(importlib.util.find_spec('rdkit'), 'Optional RDKit environment required')
class PeptideFormats(unittest.TestCase):
    def read(self, text, fmt='auto'):
        result = formats.handle(dict(text=text, format=fmt))
        self.assertEqual(result['input'], text)
        self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)
        self.assertEqual(result['lossless'], bool(result['sequence']))
        for item in result['conversions']:
            self.assertEqual(result[item['format']], item['text'])
            self.assertEqual(bool(item['text']), item['available'])
            if not item['available']:
                self.assertTrue(item['reason'])
        if result['mol']:
            self.assertEqual(Chem.MolToSmiles(Chem.MolFromMolBlock(result['mol'])), result['smiles'])
        return result

    def test_single_fasta_title_graph_and_helm_roundtrip(self):
        record = self.read('\ufeff>Lab <Example> β\r\nA C\r\nDG\r\n', 'FASTA')
        self.assertTrue(record['lossless'])
        self.assertEqual(record['sequence'], 'ACDG')
        self.assertEqual(record['title'], 'Lab <Example> β')
        self.assertEqual(record['formula'], 'C12H20N4O7S')
        self.assertEqual(record['helm'], 'PEPTIDE1{A.C.D.G}$$$$')
        self.assertEqual(record['residues'][3]['stereo'], 'Achiral')
        self.assertEqual(record['residues'][2]['name'], 'ASP')
        self.assertIn('<svg', record['svg'])
        self.assertNotIn('Example', record['svg'])
        self.assertIn('V2000', record['mol'])
        for f in ('sequence', 'fasta', 'helm'):
            copy = self.read(record[f])
            self.assertEqual((copy['atoms'], copy['bonds'], copy['smiles']),
                             (record['atoms'], record['bonds'], record['smiles']))

    def test_all_unmodified_residues_and_explicit_stereochemistry(self):
        record = self.read('ACDEFGHIKLMNPQRSTVWY')
        self.assertTrue(record['lossless'])
        self.assertEqual(record['count'], 20)
        d = self.read('PEPTIDE1{[dA].[dT].[dI]}$$$$')
        l = self.read('ATI')
        self.assertTrue(d['supported'])
        self.assertFalse(d['lossless'])
        self.assertTrue(all(x['stereo'] == 'D' for x in d['residues']))
        self.assertFalse(d['fasta'])
        self.assertNotEqual(d['smiles'], l['smiles'])
        self.assertEqual(d['formula'], l['formula'])
        self.assertEqual(self.read(d['helm'])['smiles'], d['smiles'])

    def test_cyclic_record_keeps_the_closing_bond(self):
        cyclic = self.read('PEPTIDE1{A.C.D.G}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$')
        reverse = self.read('PEPTIDE1{A.C.D.G}$PEPTIDE1,PEPTIDE1,4:R2-1:R1$$$')
        self.assertTrue(cyclic['supported'])
        self.assertEqual(cyclic['smiles'], reverse['smiles'])
        self.assertEqual(cyclic['formula'], 'C12H18N4O6S')
        self.assertEqual(cyclic['links'], [{'kind':'Head-to-tail', 'from':1, 'to':4}])
        self.assertFalse(cyclic['sequence'])
        self.assertFalse(cyclic['fasta'])
        self.assertIn('crosslinks', cyclic['warnings'][0])

    def test_caps_d_and_disulfide_keep_helm_indices(self):
        text = 'PEPTIDE1{[ac].[dA].C.G.C.[am]}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$'
        r = self.read(text)
        self.assertEqual(r['helm'], text)
        self.assertEqual(r['caps'], ['N-acetyl', 'C-terminal amide'])
        self.assertEqual(r['residues'][0]['index'], 2)
        self.assertEqual(r['residues'][-1]['index'], 5)
        self.assertEqual(r['links'], [{'kind':'Disulfide', 'from':3, 'to':5}])
        self.assertTrue(r['supported'])
        self.assertFalse(r['lossless'])
        self.assertTrue(r['mol'])
        for loss in ('terminal caps', 'crosslinks', 'stereochemistry'):
            self.assertIn(loss, r['warnings'][0])

    def test_unknown_and_ambiguous_input_is_visible_without_fabricating_a_graph(self):
        unknown = self.read('PEPTIDE1{A.[unknown].G}$$$$')
        self.assertEqual(unknown['residues'][1]['token'], '[unknown]')
        self.assertIn('2', unknown['warnings'][0])
        for text in ('aC', 'CX', 'GA-K', 'PEPTIDE1{[dG].A}$$$$', 'PEPTIDE1{A.[ac].A}$$$$',
                     'PEPTIDE1{A.G}|PEPTIDE2{C.G}$$$$', 'PEPTIDE1{G.C}$$group$$',
                     'PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$',
                     'PEPTIDE1{C.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$',
                     'PEPTIDE1{C.C}$PEPTIDE1,PEPTIDE1,1:R3-2:R3|PEPTIDE1,PEPTIDE1,2:R3-1:R3$$$'):
            with self.subTest(text=text):
                r = self.read(text)
                self.assertFalse(r['supported'])
                self.assertFalse(r['svg'])
                self.assertFalse(any(c['available'] for c in r['conversions']))

    def test_invalid_input_and_limits(self):
        for text in ('', '\x00', '>x\nAC\n>y\nGT', '>\nAC', 'A42', 'A'*65, 'W'*65537,
                     'PEPTIDE1{G.C}', 'PEPTIDE1{A..G}$$$$'):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    formats.handle(dict(text=text))
        for q in (None, [], dict(text='AC', format='DNA'), dict(text=12)):
            with self.assertRaises(ValueError):
                formats.handle(q)
        large = self.read('W'*64)
        self.assertFalse(large['supported'])
        self.assertIn('512', large['warnings'][0])

    def test_mismatched_stereo_or_missing_link_blocks_translation(self):
        wrong = Chem.MolFromSequence('AC')
        with patch.object(formats.Chem, 'MolFromHELM', return_value=wrong):
            self.assertFalse(self.read('PEPTIDE1{[dA].C}$$$$')['supported'])
        wrong = Chem.MolFromSequence('CGC')
        with patch.object(formats.Chem, 'MolFromHELM', return_value=wrong):
            r = self.read('PEPTIDE1{C.G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$')
            self.assertFalse(r['supported'])
            self.assertIn('bond', r['warnings'][0])

    def test_one_unverified_export_does_not_replace_the_input(self):
        with patch.object(formats.Chem, 'MolFromMolBlock', return_value=None):
            r = self.read('CGC')
            self.assertTrue(r['lossless'])
            self.assertFalse(r['mol'])
            self.assertTrue(r['svg'])
            self.assertTrue(r['helm'])


if __name__ == '__main__':
    unittest.main()

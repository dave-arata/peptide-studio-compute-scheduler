"""Local checks for the Campaigns contract. No live queue or network required."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

import studio_artifacts as artifacts
import studio_campaigns as campaigns
import studio_queue as queue


class Contracts(unittest.TestCase):
    def setUp(self):
        space = tempfile.TemporaryDirectory()
        self.addCleanup(space.cleanup)
        self.root = Path(space.name)
        self.q = SimpleNamespace(PY={'dock': Path(sys.executable)}, parse=queue.parse,
                                 matches=queue.matches, folder=lambda _: self.root)

    def test_catalog(self):
        specs = queue.catalog()
        catalog = artifacts.contract(specs)
        self.assertEqual(catalog['version'], 1)
        self.assertEqual(set(catalog['tasks']), set(specs))
        labels = catalog['types']
        for task in catalog['tasks'].values():
            for choices in task['inputs'].values():
                self.assertTrue(set(choices).issubset(labels))
            self.assertTrue(set(task['outputs'].values()).issubset(labels))
        self.assertEqual(artifacts.fingerprint(self.q, 'library_build'),
                         artifacts.fingerprint(self.q, 'library_build'))

    def test_typed_links(self):
        first = dict(id='a', name='Collection', kind='library_build', depends=[], params={})
        second = dict(id='b', name='Prepare', kind='dock_prep_ligand', depends=['a'], params={})
        specs = queue.catalog()
        for valid, name in [(True, 'compounds.sdf'), (False, 'compounds.csv'),
                            (False, 'query.smarts'), (False, 'rule.rxn')]:
            with self.subTest(name=name):
                second['params']['ligand_file'] = '@a/' + name
                if valid:
                    artifacts.validate(dict(stages=[first, second]), specs)
                else:
                    with self.assertRaisesRegex(ValueError, 'Prepare'):
                        artifacts.validate(dict(stages=[first, second]), specs)

    def test_chain_ambiguity(self):
        source = self.root / 'test.pdb'
        source.write_text('ATOM      1  CA  GLY A   1\nATOM      2  CA  ALA B   2\n')
        p = dict(peptide=str(source))
        self.assertIn('Multiple chains', artifacts.chain_note('md_prepare', p))
        self.assertFalse(artifacts.chain_note('md_prepare', dict(p, chain='*')))
        self.assertFalse(artifacts.chain_note('inspect', p))
        source.write_text('ATOM      1  CA  GLY A   1\nENDMDL\nATOM      2  CA  ALA B   2\n')
        self.assertFalse(artifacts.chain_note('md_dynamics', p))

    def test_missing_runtime(self):
        self.q.PY['dock'] = self.root / 'absent.exe'
        with self.assertRaisesRegex(ValueError, 'RDKit runtime missing'):
            artifacts.local_request(self.q, dict(op='capabilities'))

    def test_preview(self):
        caps = artifacts.local_request(self.q, dict(op='capabilities'))
        self.assertTrue(caps['rdkit'])
        self.assertGreater(caps['descriptors'], 0)
        source = self.root / 'sample.csv'
        source.write_text('ref,structure\nx,CO\ny,CO\nz,bad!\n')
        values = dict(mode='SMILES table', file=str(source), id_column='ref', smiles_column='structure')
        sample = artifacts.local_request(self.q, dict(op='preview', params=values))
        self.assertEqual([s['status'] for s in sample['rows']], ['accepted', 'duplicate', 'invalid'])
        self.assertEqual(sample['rows'][0]['id'], 'x')

    def test_sealed_totals(self):
        source = self.root / 'summary.json'
        sample = dict(records=5, accepted=3, invalid=1, duplicate=1)
        source.write_text(json.dumps(sample))
        record = dict(task='local', manifest=campaigns._archive(self.root))
        self.assertEqual(campaigns._library_summary(self.q, record), sample)
        source.write_text(json.dumps(dict(sample, records=12)))
        self.assertIsNone(campaigns._library_summary(self.q, record))
        record['manifest'] = campaigns._archive(self.root)
        self.assertIsNone(campaigns._library_summary(self.q, record))


if __name__ == '__main__':
    unittest.main()

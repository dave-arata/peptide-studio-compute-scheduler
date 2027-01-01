"""Database browser tests use bundled coordinates and simulated RCSB responses."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import urllib.parse

import studio_pdb as db


class MoleculeBrowserTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(db, 'CACHE', self.root/'cache'))
        self.fetch = self.enterContext(patch.object(db, 'fetch', side_effect=AssertionError('Unexpected network request')))

    def local(self, query='', **filters):
        return db.search(query, filters={'source':'suggested', **filters})['hits']

    def test_bundles_and_traces(self):
        rows = self.local()
        self.assertEqual(len(rows), 7)
        for item in rows:
            code = item['code']
            with self.subTest(code=code):
                self.assertTrue(item['bundled'] and item['reason'] and item['organisms'])
                trace = db.preview(code)
                self.assertEqual(trace['digest'], db.DIGESTS[code])
                self.assertEqual(len(trace['legend']), item['count'])
                self.assertEqual(trace['points'][0][4], 0)
                for a, b in zip(trace['points'], trace['points'][1:]):
                    if a[3] != b[3]:
                        self.assertEqual(b[4], 0)
        self.assertEqual(len(db.preview('1L2Y')['points']), 20)
        self.assertEqual(len(db.preview('1UBQ')['points']), 76)
        self.assertFalse(db.CACHE.exists())
        path = Path(db.download('1L2Y'))
        self.assertEqual(path.read_bytes(), (db.EXAMPLES/'1L2Y.pdb').read_bytes())
        self.assertEqual(db.import_local(path), str(path))
        self.fetch.assert_not_called()

    def test_local_filters(self):
        self.assertEqual([h['code'] for h in self.local('fab', family='Antibody')], ['1FDL','1N8Z'])
        self.assertEqual([h['code'] for h in self.local('homo kinase', chains='single')], ['1E1V'])
        self.assertEqual([h['code'] for h in self.local(method='nmr')], ['1L2Y'])
        self.assertFalse(self.local(method='nmr', resolution='3'))
        self.assertEqual([h['code'] for h in self.local(chains='multiple', resolution='1.5')], ['4INS'])
        self.assertEqual(self.local(sort='resolution')[-1]['code'], '1L2Y')
        self.assertFalse(self.local('lysozyme',family='Kinase'))
        self.fetch.assert_not_called()

    def test_reject_unexpected_inputs(self):
        for invalid in ['../1UBQ', 'file.pdb', '', None]:
            with self.assertRaises(ValueError):
                db.preview(invalid)
        for filters in [{'source':'file'},{'length':'3'},{'family':'Kinase'},{'resolution':'-1'}]:
            with self.assertRaises(ValueError):
                db.search('gene', filters=filters)
        with self.assertRaises(ValueError):
            db.search('gene', start=-1)
        self.fetch.assert_not_called()

    def test_changed_example(self):
        (self.root/'1UBQ.pdb').write_bytes(b'changed')
        with patch.object(db, 'EXAMPLES', self.root):
            with self.assertRaisesRegex(ValueError, 'bundled'):
                db.preview('1UBQ')
        self.fetch.assert_not_called()

    def test_gap_breaks(self):
        lines = (db.EXAMPLES/'1UBQ.pdb').read_bytes().splitlines()
        alpha = [r for r in lines if r.startswith(b'ATOM  ') and r[12:16].strip()==b'CA']
        with patch.object(db, '_coordinates', return_value=b'\n'.join([alpha[0],alpha[1],alpha[8],b'TER',alpha[9]])):
            self.assertEqual([p[4] for p in db.preview('1UBQ')['points']], [0,1,0,0])

    def test_archive_cache_is_separate_from_local_files(self):
        raw = (db.EXAMPLES/'1UBQ.pdb').read_bytes()
        db.store(raw, '2ABC')
        self.fetch.side_effect = [raw, raw.replace(b'1UBQ',b'2ABC',1)]
        with self.assertRaisesRegex(ValueError, 'identifier'):
            db.preview('2ABC')
        trace = db.preview('2ABC')
        cached = Path(db.download('2ABC'))
        self.assertEqual(hashlib.sha256(cached.read_bytes()).hexdigest(), trace['digest'])
        self.assertEqual(self.fetch.call_count, 2)
        cached.write_bytes(b'changed')
        with self.assertRaisesRegex(ValueError, 'Cached coordinates'):
            db.preview('2ABC')

    def test_archive_search_and_direct_id_filter(self):
        entry = {'rcsb_id':'2ABC','struct':{'title':'Model protein'},
                 'rcsb_entry_info':{'resolution_combined':[1.8], 'deposited_polymer_entity_instance_count':1},
                 'exptl':[{'method':'X-RAY DIFFRACTION'}],
                 'polymer_entities':[{'entity_poly':{'type':'polypeptide(L)', 'pdbx_strand_id':'A', 'rcsb_sample_sequence_length':24},
                                      'rcsb_entity_source_organism':[{'ncbi_scientific_name':'Homo sapiens'}]}],
                 'nonpolymer_entities':[{'pdbx_entity_nonpoly':{'comp_id':'ZN'}}]}
        ids = {'result_set':[{'identifier':'2ABC'}], 'total_count':16}
        details = json.dumps({'data':{'entries':[entry]}}).encode()
        self.fetch.side_effect = [json.dumps(ids).encode(), details, details]
        results = db.search('model', start=15, filters={'chains':'single','resolution':'2','sort':'resolution','method':'xray'})
        self.assertEqual(results['total'],16)
        hit, = results['hits']
        self.assertEqual((hit['organisms'],hit['chains'],hit['components']),('Homo sapiens','A 24','ZN'))
        url = self.fetch.call_args_list[0].args[0]
        query = json.loads(urllib.parse.parse_qs(urllib.parse.urlparse(url).query)['json'][0])
        self.assertEqual(query['request_options']['paginate'], {'start':15, 'rows':15})
        self.assertEqual(query['request_options']['sort'][0]['direction'], 'asc')
        self.assertEqual(len(query['query']['nodes']), 5)
        self.assertEqual(db.search('2abc', filters={'resolution':'1.5'})['hits'],[])
        self.assertEqual(self.fetch.call_count, 3)


if __name__ == '__main__':
    unittest.main()

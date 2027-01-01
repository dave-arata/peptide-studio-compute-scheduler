import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import studio_flex_validation as v


class TestPairedStudy(unittest.TestCase):
    def setUp(self):
        self.p,self.rows=v.protocol()
        self.data=v.material(self.p)
        self.results=json.loads((v.STUDY/'results.json').read_bytes())

    def test_fixed_study(self):
        v.verify(self.results)
        self.assertEqual(v.independence(self.p,self.data),self.results['similarities'])
        self.assertEqual(len(self.data),6)
        for row in self.results['rows']:
            self.assertEqual(len(row['attempts']),3)
            for t in row['attempts']:
                self.assertFalse(t['failure'])
                for method in v.ARMS:
                    self.assertEqual(t[method]['bestId'],t['rigid']['bestId'])

    def test_no_reused_scaffolds_or_receptor(self):
        first,second=self.p['cases'][:2]
        self.data[second['code']]=self.data[first['code']]
        with self.assertRaisesRegex(ValueError,'Reused receptor'):
            v.independence(self.p,self.data)
        second['group']=first['group']
        with self.assertRaisesRegex(ValueError,'scaffold'):
            v.independence(self.p,v.material(self.p))

    def test_bad_manifest_before_answers(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            (d/'predictions.json').write_text('{}')
            with patch.object(v,'material',side_effect=AssertionError('Early answer read')):
                with self.assertRaises(ValueError):
                    v.evaluate(self.p,self.rows,self.data,d,'0'*64)

    def test_failed_search_stays_visible(self):
        a=self.results['rows'][0]['attempts']
        a[1]={'seed':a[1]['seed'],'failure':'Failed'}
        v.verify(self.results)
        a.pop(1)
        with self.assertRaises(ValueError):
            v.verify(self.results)

    def test_mixed_pools_rejected(self):
        self.results['rows'][0]['attempts'][0]['flexible']['bestSampled']=0
        with self.assertRaises(ValueError):
            v.verify(self.results)

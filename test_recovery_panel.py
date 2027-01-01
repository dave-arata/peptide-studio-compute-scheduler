"""Acceptance tests on frozen inputs and replayable transforms. No jobs, network or user state."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_recovery as r


class Recovery(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=r.plan()
        cls.data=r.dataset(cls.p)
        cls.result=json.loads((r.ROOT/'results.json').read_bytes())

    def test_report_and_split(self):
        p=self.p
        r.validate(r.KIND,dict(protocol=r.PROTOCOL))
        r.audit(p,self.result['rows'])
        self.assertEqual(self.result['checks'],r.split_check(p,self.data))
        self.assertEqual(self.result['panelHash'],r.PANEL)
        self.assertEqual([c['code'] for c in p['cases'] if c['split']=='test'],['1WEJ','3MXW','1STP','2DRI'])
        for i,j in [(0,1),(3,4)]:
            changed=copy.deepcopy(p)
            changed['cases'][j]['group']=p['cases'][i]['group']
            with self.assertRaisesRegex(ValueError,'crosses split'):
                r.split_check(changed,self.data)
        with self.assertRaisesRegex(ValueError,'Related sequence'):
            r.split_check(p,{**self.data,'1WEJ':self.data['1AHW']})

    def test_every_reported_transform_recovers_its_metric(self):
        references=r.dataset(self.p,True)
        for row in self.result['rows']:
            key=row['code']
            error,transfer,fixed,mobile=r.metric(self.data[key],references[key])
            self.assertEqual((row['transfer'],row['fixed'],row['mobile']),(transfer,fixed,mobile))
            for a in row['attempts']:
                for pose in a['poses']:
                    self.assertAlmostEqual(pose['rmsd'],error(pose),delta=.000006)

    def test_repeated_or_missing_cases_poses_and_ranks(self):
        for corrupt in [lambda x:x.pop(),lambda x:x[1].update(code='1AHW'),
                        lambda x:x[0]['attempts'][1].update(seed=127),
                        lambda x:x[2]['attempts'][2]['poses'][0]['members'].append(4),
                        lambda x:x[3]['summary'].update(hits=3),
                        lambda x:x[0]['attempts'][0]['poses'][0].update(score=-1e9)]:
            rows=copy.deepcopy(self.result['rows'])
            corrupt(rows)
            with self.assertRaises(ValueError):
                r.audit(self.p,rows)

    def test_answer_access_and_failure_accounting(self):
        with tempfile.TemporaryDirectory() as folder:
            out=Path(folder)
            with patch.object(r,'dataset',side_effect=AssertionError('Opened coordinates too early')), \
                 patch.object(r,'predict',side_effect=RuntimeError('unavailable')) as search:
                digest=r.freeze(self.p,self.data,out,lambda n,s:None)
                self.assertEqual(search.call_count,21)
                for call in search.call_args_list:
                    self.assertIn(call.args[0],self.data.values())
            result=r.reveal(self.p,self.data,out,digest)
            for row in result['rows']:
                self.assertEqual(row['summary']['failed'],3)
                self.assertEqual(row['summary']['hits'],0)
                self.assertIsNone(row['summary']['best'])
                self.assertTrue(all('unavailable' in a['reason'] for a in row['attempts']))
            (out/'predictions.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'changed before evaluation'):
                r.reveal(self.p,self.data,out,digest)

    def test_seed_precision_and_transfer_separation(self):
        attempts=[dict(poses=[dict(rmsd=v)],reason='') for v in (1.,2.,3.)]
        self.assertEqual(r.summary(attempts,2)['hits'],2)
        self.assertEqual(r.summary(attempts,2)['interval'],[.20766,.938508])
        self.assertTrue(all(c['transfer']<2 for c in self.result['rows']))
        self.assertEqual(sum(c['summary']['hits'] for c in self.result['rows']),0)


if __name__=='__main__':
    unittest.main()

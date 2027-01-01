"""Blind search contract and geometric checks for the frozen Fab panel."""
import json
import unittest
from unittest.mock import patch

import numpy as np

import studio_ab_audit as audit
import studio_recovery as panel


class FabAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.protocol = panel.plan()
        cls.source = panel.dataset(cls.protocol)['1AHW']
        # The search cannot use the recovery reader to inspect an answer.
        with patch.object(panel,'dataset',side_effect=AssertionError('Reference leaked')), \
             patch.object(panel,'metric',side_effect=AssertionError('Reference fit during search')):
            cls.original = audit.search(cls.source,127)
            cls.enhanced = audit.search(cls.source,127,enhanced=True)

    def test_valid_transforms_and_traceable_ranking(self):
        for result,count,refine in ((self.original,64,8),(self.enhanced,512,16)):
            trials,picks = result['trials'],result['picks']
            self.assertEqual([t['id'] for t in trials],list(range(1,count+1)))
            self.assertEqual(len(picks),5)
            self.assertEqual(len(set(picks)),5)
            scores = [trials[i-1]['score'] for i in picks]
            self.assertEqual(scores,sorted(scores,reverse=True))
            self.assertEqual(sum(t['refined'] for t in trials),refine)
            for t in trials:
                if not t['refined']:
                    for name in ('rotation','translation'):
                        self.assertEqual(t['initial'][name],t[name])
                for pose in (t,t['initial']):
                    r = np.array(pose['rotation'])
                    self.assertTrue(np.allclose(r@r.T,np.eye(3),atol=1.e-10))
                    self.assertAlmostEqual(np.linalg.det(r),1.,10)
                    self.assertEqual(np.shape(pose['translation']),(3,))
            json.dumps(result,allow_nan=False)

    def test_original_trial_representatives_still_match_the_frozen_worker(self):
        old = json.loads((panel.ROOT/'results.json').read_bytes())
        rows = next(row for row in old['rows'] if row['code']=='1AHW')
        attempt = next(x for x in rows['attempts'] if x['seed']==127)
        self.assertEqual(self.original['picks'],[x['representative'] for x in attempt['poses']])
        for x in attempt['poses']:
            t = self.original['trials'][x['representative']-1]
            for attribute in ('rotation','translation'):
                np.testing.assert_allclose(t[attribute],x[attribute],atol=.001)

    def test_sobol_starts_are_seeded_and_stay_in_the_disk(self):
        a = np.array([[x,y,0.] for x in range(-10,11,2) for y in range(-10,11,2)])
        b = np.array([[0.,0.,0.],[1.,2.,3.],[-1.,-2.,-3.]])
        def generate(seed):
            return [np.column_stack((r,c)) for r,c in audit._starts(a,b,seed)]
        first = generate(127)
        self.assertEqual(len(first),512)
        np.testing.assert_array_equal(first,generate(127))
        self.assertFalse(np.array_equal(first,generate(331)))
        self.assertLessEqual(np.max(np.linalg.norm(np.asarray(first)[:,:2,3],axis=1)),8.)

    def test_only_unbound_coordinates_enter_the_search(self):
        with self.assertRaises(ValueError):
            audit.search(dict(self.source,reference={}),127,True)
        with self.assertRaises(ValueError):
            audit.search(self.source,0,True)
        with self.assertRaises(ValueError):
            audit.search(self.source,127,'original')


if __name__=='__main__':
    unittest.main()

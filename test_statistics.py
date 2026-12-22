"""Independent synthetic controls for the analysis diagnostics."""
import unittest
import studio_statistics as stats
import studio_ensemble as ensemble
try:
    import numpy as np
except ImportError:
    np=None


@unittest.skipIf(np is None,'numpy required')
class TestDiagnostics(unittest.TestCase):
    def test_autocorrelation_and_split_variance(self):
        rng=np.random.default_rng(6)
        x=rng.normal(size=(4,2000,1))
        held=np.repeat(x[:,:100],20,axis=1)
        self.assertLess(stats.effective_size(held[0])[0],200)
        self.assertGreater(stats.effective_size(x[0])[0],1200)
        self.assertLess(abs(stats.split_rhat(x)[0]-1),.01)
        x[2]+=5
        self.assertGreater(stats.split_rhat(x)[0],1.5)
        self.assertEqual(stats.split_rhat(x[:1]),[None])
        self.assertEqual(stats.effective_size(np.ones((200,1))),[None])
        self.assertEqual(stats.split_rhat(np.zeros((2,100,2))),[None,None])
        self.assertEqual(stats.effective_size(x[0,:4]),[None])

    def test_nearest_real_frame_and_duplicate_states(self):
        x=np.zeros((2,4,2,3))
        x[0,2:,:,0]=4
        x[1,0:2,:,0]=4
        r=stats.cluster_frames(x,[3,4],[2,4,6,8],3)
        self.assertEqual(r['membership'],[[1,1,2,2],[2,2,1,1]])
        self.assertEqual([g['timePs'] for g in r['groups']],[2,6])
        self.assertEqual([g['counts'] for g in r['groups']],[[2,2],[2,2]])
        self.assertEqual(r['groups'][0]['spreadA'],0)
        self.assertEqual(stats.cluster_frames(x,[3,4],[2,4,6,8],3),r)

    def test_box_and_sampling(self):
        data=dict(params=dict(clusters=2),runs=[1,2],times=(1,20001,1),groups=[[0],[1]],rows=[{}],partner=[1])
        sample=stats.Samples(data)
        self.assertEqual(sample.stride,3)
        sample.add(0,0,np.array([[0,0,0]]),[False],np.array([[0,0,0],[8,0,0]]),np.eye(3))
        self.assertEqual(sample.separated,1)
        data.update(times=(1,17,1))
        sample=stats.Samples(data)
        for run in range(2):
            for i in range(16):
                sample.add(run,i,np.array([[0,0,0]]),[i>=8],np.zeros((2,3)),np.eye(3))
        warnings=[]
        d=sample.report(np.array([[0,0,0]]),warnings)
        self.assertEqual(d['contacts']['drift'],[[100.],[100.]])
        self.assertEqual(d['boxes'],32)
        self.assertEqual(d['separated'],0)
        self.assertEqual(len(d['clusters']['groups']),1)
        sample.hit[0,:,:]=True
        sample.hit[1,:,:]=False
        warnings=[]
        sample.report(np.array([[0,0,0]]),warnings)
        self.assertTrue(any('undefined split R-hat' in s for s in warnings))


class CrossCheck(unittest.TestCase):
    def test_masks_and_clocks(self):
        a=dict(params=dict(parent='a',cutoff=4,blocks=2),times=[1,9,1],fitSites=['A:2','A:3','A:4'],
               partnerSites=['A:5'],rows=[dict(site='A:3',residue='ARG')])
        b=dict(a,params=dict(a['params'],parent='b'),rows=[dict(site='A:3',residue='LYS')])
        ensemble.compatible(a,b)
        for change in [dict(times=[1,8,1]),dict(fitSites=['A:2']),dict(partnerSites=['A:6']),
                       dict(rows=[dict(site='A:1')]),dict(params=dict(b['params'],cutoff=3))]:
            with self.assertRaises(ValueError):ensemble.compatible(a,dict(b,**change))
        with self.assertRaises(ValueError):ensemble.compatible(a,a)

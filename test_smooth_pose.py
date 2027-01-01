"""Only the previously seen ligand panel is used for regression tests."""
import json
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import qmc

import studio_recovery as panel
import studio_smooth_pose as method


class SmoothContactTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = panel.dataset(panel.plan())['3PTB']
        geom = method.geometry(cls.source)
        cls.field = method._Contacts(cls.source,*geom)
        cls.center = geom[1]
        cls.body = geom[2]-geom[2].mean(0)

    def test_initial_transforms_and_order(self):
        arms,centers = method._starts(127,self.body,self.center)
        self.assertEqual(arms.shape,(4096,len(self.body),3))
        u = qmc.Sobol(6,scramble=True,seed=127).random_base2(12)
        np.testing.assert_allclose(centers,self.center+10*u[:,3:]-5,atol=1e-12)
        a,b,c = u[0,:3]
        q = [np.sqrt(1-a)*f(2*np.pi*b) for f in (np.sin,np.cos)]
        q += [np.sqrt(a)*f(2*np.pi*c) for f in (np.sin,np.cos)]
        np.testing.assert_allclose(arms[0], Rotation.from_quat(q).apply(self.body), atol=1e-12)

    def test_translation_and_exponential_rotation_gradients(self):
        def func(x):
            return method._objective(x,self.body,self.center,self.field)
        for x in (np.zeros(6),np.array([.1,-.15,.23, .12,-.5,.01]),
                  np.array([.60,.52,-.61, .71,-1.81,.78])):
            value,jac = func(x)
            self.assertTrue(np.isfinite(value))
            numeric = [(func(x+e)[0]-func(x-e)[0])/2e-6 for e in 1e-6*np.eye(6)]
            np.testing.assert_allclose(numeric,jac,atol=5e-6,rtol=1e-6)

    def test_sparse_sampling_and_local_sums_agree(self):
        a,c = method._starts(557,self.body,self.center)
        p = a[:17]+c[:17,None,:]
        np.testing.assert_allclose(self.field.evaluate(p),
            [self.field.evaluate(x,True)[0] for x in p],atol=1e-10,rtol=1e-12)

    def test_iteration_limit_and_false_convergence_both_rejected(self):
        for success,reason in ((False,'iteration limit'),(True,'gradient check')):
            fit = SimpleNamespace(status=int(not success),success=success,x=np.zeros(6))
            with patch.object(method,'minimize',return_value=fit):
                self.assertEqual(method._refine(self.body,self.center,self.field,-1e6),reason)

    def test_active_bound_is_stationary_in_feasible_directions(self):
        fit = SimpleNamespace(success=True,x=method.BOUNDS.copy())
        with patch.object(method,'minimize',return_value=fit):
            with patch.object(method,'_objective',return_value=(-1.,-np.ones(6))):
                self.assertEqual(method._refine(self.body,self.center,self.field,0.)[2],0.)
            with patch.object(method,'_objective',return_value=(-1.,np.ones(6))):
                self.assertEqual(method._refine(self.body,self.center,self.field,0.),'gradient check')

    def test_no_failed_step_changes_original_poses_or_drops_counts(self):
        with patch.object(method,'_refine',return_value='gradient check'):
            result = method.search(self.source,127)
        self.assertEqual(result['reasons'],{'gradient check':32})
        self.assertEqual(result['converged'],0)
        self.assertIsNone(result['maxResidual'])
        arms,centers = method._starts(127,self.body,self.center)
        for pose in result['poses']:
            i = pose['id']-1
            self.assertIsNot(pose['converged'],True)
            np.testing.assert_allclose(pose['xyz'],arms[i]+centers[i],atol=1e-12)

    def test_nonfinite_or_worse_fit_cannot_pass(self):
        fit = SimpleNamespace(success=True,x=np.zeros(6))
        with patch.object(method,'minimize',return_value=fit):
            with patch.object(method,'_objective',return_value=(np.nan,np.zeros(6))):
                self.assertEqual(method._refine(self.body,self.center,self.field,0.),'gradient check')
            with patch.object(method,'_objective',return_value=(2.,np.zeros(6))):
                self.assertEqual(method._refine(self.body,self.center,self.field,0.),'score decreased')

    def test_search_is_finite_sorted_and_returns_only_rigid_transforms(self):
        result = method.search(self.source,127)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result['attempted'],32)
        self.assertEqual(result['converged']+sum(result['reasons'].values()),32)
        self.assertGreater(result['converged'],28)
        self.assertLessEqual(result['maxResidual'],method.TOLERANCE)
        poses = result['poses']
        self.assertEqual(len({p['id'] for p in poses}),10)
        scores = [p['score'] for p in poses]
        self.assertEqual(scores,sorted(scores,reverse=True))
        for i,p in enumerate(poses):
            xyz = np.array(p['xyz'])
            np.testing.assert_allclose(method.cdist(xyz,xyz),method.cdist(self.body,self.body),atol=1e-10)
            self.assertAlmostEqual(self.field.evaluate(xyz[None])[0],p['score'],places=8)
            self.assertTrue(all(panel.rms(xyz,np.array(q['xyz']))>2 for q in poses[:i]))


if __name__=='__main__':
    unittest.main()

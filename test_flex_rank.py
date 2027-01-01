"""Input-only regression tests, two 0.28 development receptors. No labels."""
import copy
import json
import unittest
import numpy as np
from scipy.spatial.distance import cdist
import studio_flex_rank as flex
import studio_ligand_audit as ligand
import studio_recovery as panel


class LocalRankingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = panel.plan()
        selected = {c['code'] for c in p['cases'] if c['track']=='ligand' and c['split']=='development'}
        assert {'3PTB','3HS4'} <= selected
        cls.source = panel.dataset(p)['3PTB']
        cls.base = ligand.sample(cls.source,127,False)
        # A small fixed subset keeps the unit tests fast.
        cls.base.update(trials=cls.base['trials'][:96],picks=[1])
        cls.report = flex.rerank(cls.source,cls.base)

    def test_sampling_is_held_fixed(self):
        self.assertEqual(set(self.report),{'rigid','reranked','flexible'})
        self.assertNotIn('details',self.base['trials'][0])
        self.assertEqual(self.report,flex.rerank(self.source,copy.deepcopy(self.base)))
        json.dumps(self.report,allow_nan=False)
        for arm in ['reranked','flexible']:
            result = self.report[arm]
            self.assertTrue(1<=len(result['picks'])<=5)
            self.assertEqual(len(set(result['picks'])),len(result['picks']))
            winner = max(result['trials'],key=lambda t:t['score'])
            self.assertEqual(result['picks'][0],winner['id'])
            for orig,t in zip(self.base['trials'],result['trials'],strict=True):
                for k in ('id','rotation','translation','initial','refined'):
                    self.assertEqual(orig[k],t[k])

    def test_movement_cost_is_charged_and_rigid_choice_remains_available(self):
        changed = []
        for r,t in zip(self.report['reranked']['trials'],self.report['flexible']['trials'],strict=True):
            self.assertGreaterEqual(t['score'],r['score']-1e-8)
            d = t['details']
            self.assertEqual(r['details']['moves'],[])
            self.assertEqual(r['details']['strain'],0)
            self.assertLessEqual(len(d['moves']),flex.MAX_MOVES)
            if d['moves']:
                changed.append(d)
                self.assertGreater(d['strain'],0)
            else:
                self.assertEqual(d,r['details'])
        self.assertTrue(changed)

    def test_moves_reconstruct_exact_contacts_with_rigid_geometry(self):
        xyz,center,ideal,atoms,_ = ligand.geometry(self.source)
        states = flex._states(self.source,xyz,center,atoms)
        known = {(alt.info['residue'],alt.info['degrees']):(idx,alt) for idx,alts in states for alt in alts}
        for t in self.report['flexible']['trials']:
            d = t['details']
            receptor = xyz.copy()
            cost = 0.
            for move in d['moves']:
                idx,alt = known[move['residue'],move['degrees']]
                receptor[idx] = alt.coords
                np.testing.assert_allclose(cdist(alt.coords,alt.coords),cdist(xyz[idx],xyz[idx]),atol=1e-10)
                self.assertLessEqual(move['displacement'],4.5)
                cost += alt.cost
            self.assertEqual(d['strain'],round(cost,5))
            distances = cdist(ideal@np.array(t['rotation']).T+t['translation'],receptor)
            self.assertEqual(d['clashes'],int((distances<2.2).sum()))
            self.assertEqual(d['minDistance'],round(float(distances.min()),4))

    def test_locked_residues_and_no_admissible_moves(self):
        source = dict(self.source,pdb='\n'.join(l[:17]+'PRO'+l[20:] for l in self.source['pdb'].splitlines()))
        result = flex.rerank(source,self.base)
        self.assertEqual(result['flexible']['trials'],result['reranked']['trials'])
        self.assertIn('Rigid receptor retained',result['flexible']['warnings'][-1])

    def test_receptor_contacts_remain_clear_after_combining_changes(self):
        xyz,center,ideal,atoms,_ = ligand.geometry(self.source)
        sites = flex._states(self.source,xyz,center,atoms)
        lines = self.source['pdb'].splitlines()
        visited = set()
        self.assertLessEqual(len(sites),flex.MAX_SITES)
        for idx,alts in sites:
            label = lines[idx[0]][17:27]
            self.assertNotIn(label,visited)
            visited.add(label)
            fixed = np.array([i for i,line in enumerate(lines)
                if i not in idx and not (line[17:27]==label and line[12:16].strip() in ('CA','CB'))])
            lower = np.minimum(flex._floor(atoms[idx],atoms[fixed]),cdist(xyz[idx],xyz[fixed])-.03)
            for alt in alts:
                self.assertTrue(np.all(cdist(alt.coords,xyz[fixed])>=lower))
        known = {(alt.info['residue'],alt.info['degrees']):(idx,alt) for idx,alts in sites for alt in alts}
        combined = 0
        for t in self.report['flexible']['trials']:
            moves = [known[m['residue'],m['degrees']] for m in t['details']['moves']]
            for step,(idx,state) in enumerate(moves):
                for other,prev in moves[:step]:
                    lower = np.minimum(flex._floor(atoms[idx],atoms[other]),cdist(xyz[idx],xyz[other])-.03)
                    self.assertTrue(np.all(cdist(state.coords,prev.coords)>=lower))
                    combined += 1
        self.assertGreater(combined,0)

    def test_static_and_partitioned_terms_agree(self):
        # The rigid score must not depend on which atoms had eligible alternatives.
        from unittest.mock import patch
        with patch.object(flex,'_states',return_value=[]):
            rigid = flex.rerank(self.source,self.base)['reranked']
        reported = self.report['reranked']
        self.assertEqual(rigid['picks'],reported['picks'])
        for a,b in zip(rigid['trials'],reported['trials'],strict=True):
            self.assertAlmostEqual(a['score'],b['score'],places=9)
            self.assertEqual(a['details'],b['details'])

    def test_no_missing_or_mislabeled_trial(self):
        for rows in [[],self.base['trials'][1:]]:
            with self.assertRaises(ValueError):
                flex.rerank(self.source,dict(self.base,trials=rows))


if __name__=='__main__':
    unittest.main()

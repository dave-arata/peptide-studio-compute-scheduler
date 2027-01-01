"""Panel tests. Only the full re-evaluation requires RDKit."""
import copy
import gzip
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_context_study as study
import studio_context_rank as m


class ContextStudy(unittest.TestCase):
    def setUp(self):
        self.p=study.protocol()
        self.r=json.loads((study.STUDY/'results.json').read_bytes())

    def test_frozen_results_and_selection(self):
        study.verify(self.r)
        self.assertEqual(len(self.r['rows']),5)
        self.assertTrue(all(v<.9 for v in self.r['similarities'].values()))
        self.assertEqual(sum(len(s['poses']) for c in self.r['rows'] for t in c['attempts']
                             for s in t['searches'].values()),457)
        for c in self.r['rows']:
            self.assertEqual(len(set([c['code'],*c['inputs']])),4)
            for t in c['attempts']:
                self.assertEqual('single' in t['searches'],c['code']=='3TCT')
                for pool,orders in t['orders'].items():
                    self.assertTrue(all(set(x)==set(t['pools'][pool]) for x in orders.values()))
                    self.assertFalse(any(k.startswith('single-') for k in t['pools'][pool]))

    def test_invalid_search_never_reads_answers(self):
        with tempfile.TemporaryDirectory() as folder,patch.object(study,'material',side_effect=AssertionError):
            out=Path(folder)
            raw=(study.STUDY/'predictions'/'predictions.json').read_bytes()
            (out/'predictions.json').write_bytes(raw)
            for name in json.loads(raw)['files']:
                (out/name).write_bytes(gzip.compress(b'{}'))
            with self.assertRaisesRegex(ValueError,'manifest'):
                study.evaluate(self.p,{},out,'a'*64)
            with self.assertRaisesRegex(ValueError,'Pose file'):
                study.evaluate(self.p,{},out,study.sha(raw))

    def test_edited_rank_geometry_and_search_rejected(self):
        for change in ('order','geometry','identity','partner','score','seed'):
            r=copy.deepcopy(self.r)
            t=r['rows'][1]['attempts'][0]
            s=t['searches']['primary']
            x=s['poses'][0]
            if change=='order': t['orders']['mixed']['vina'].reverse()
            if change=='geometry': x['valid']=not x['valid']
            if change=='identity': x['key']='single-1'
            if change=='partner': s['chains']=['A']
            if change=='score': x['vinardo']=float('nan')
            if change=='seed': s['seed']+=1
            with self.assertRaises(ValueError,msg=change):
                study.verify(r)

    def test_consensus_orders_by_ranks_not_score_magnitudes(self):
        a=[dict(valid=True,key='a',vina=-9,vinardo=-2),dict(valid=True,key='b',vina=-6,vinardo=-8),
           dict(valid=False,key='c',vina=-12,vinardo=-6)]
        self.assertEqual(m.rank(a,'consensus'),['b','a','c'])
        self.assertEqual(m.rank(a,'vina'),['c','a','b'])
        for x in a:
            x['vina']*=100
        self.assertEqual(m.rank(a,'consensus'),['b','a','c'])

    def test_missing_search_invalidates_affected_pool_only(self):
        t=self.r['rows'][0]['attempts'][0]
        t['searches']['alternate']=dict(failure='example',seed=t['seed']+m.SEED_OFFSET,poses=[])
        t['pools']['mixed']=[]
        t['orders']['mixed']={k:[] for k in m.RANKS}
        study.verify(self.r)
        self.assertTrue(t['pools']['apo'])
        t['pools']['mixed']=['primary-1']
        with self.assertRaises(ValueError):
            study.verify(self.r)

    def test_keep_paired_site_for_chain_removal(self):
        data=study.material(self.p)['3TCT']
        self.assertEqual(data['anchorChains'],['A','C'])
        self.assertEqual(m.center(data),self.r['rows'][1]['attempts'][0]['searches']['single']['center'])
        data['anchorChains']=['A','Z']
        with self.assertRaises(ValueError):
            m.center(data)

    @unittest.skipUnless(importlib.util.find_spec('rdkit'),'Docking environment required')
    def test_every_rank_and_distance_from_sealed_coordinates(self):
        computed=study.evaluate(self.p,study.material(self.p),study.STUDY/'predictions',self.r['trialHash'])
        self.assertEqual(study.verify(computed),self.r)


if __name__=='__main__':
    unittest.main()

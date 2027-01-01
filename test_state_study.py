"""Offline regression checks for the locked ligand-state experiment."""
import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_state_study as study
import studio_state_rank as model


class StateStudy(unittest.TestCase):
    def setUp(self):
        self.p=study.protocol()
        self.r=json.loads((study.STUDY/'results.json').read_bytes())

    def test_protocol_and_matched_budgets(self):
        r=study.verify(self.r)
        self.assertEqual(len(r['rows']),4)
        self.assertEqual(sum(len(s['poses']) for c in r['rows'] for t in c['attempts']
                             for s in t['searches'].values()),264)
        for row in r['rows']:
            self.assertEqual(len(set([row['code'],*row['inputs']])),4)
            for t in row['attempts']:
                runs=t['searches']
                self.assertEqual(runs['repeat']['seed'],runs['variant']['seed'])
                self.assertEqual(runs['repeat']['ligandHash'],runs['primary']['ligandHash'])
                self.assertEqual(set(t['orders']['diverse']),set(t['orders']['prepared']))
                self.assertLessEqual(len(t['orders']['baseline']),20)

    def test_validation_rejects_changed_ranks_flags_and_atom_map(self):
        for field in ('local','strain','id','pass','atomMap','charge','order','choice','source','water'):
            r=copy.deepcopy(self.r)
            row=r['rows'][0]
            t=row['attempts'][0]
            s=t['searches']['primary']
            x=s['poses'][0]
            if field=='local':x[field]=-1
            elif field=='strain':x[field]=float('nan')
            elif field=='id':x[field]+=1
            elif field=='pass':x[field]=not x[field]
            elif field=='atomMap':s['state'][field].reverse()
            elif field=='charge':s['state'][field]=1.2
            elif field=='order':t['orders']['prepared'].reverse()
            elif field=='choice':t[field]='unknown'
            elif field=='source':s['receptorHash']='f'*64
            elif field=='water':row['waters'].pop()
            with self.assertRaises(ValueError,msg=field):study.verify(r)

    def test_predictions_required_before_any_reference(self):
        with tempfile.TemporaryDirectory() as temp,patch.object(study,'material',side_effect=AssertionError):
            out=Path(temp)
            raw=(study.STUDY/'predictions'/'predictions.json').read_bytes()
            (out/'predictions.json').write_bytes(raw)
            with self.assertRaisesRegex(ValueError,'manifest'):study.evaluate(self.p,{},out,'a'*64)
            with self.assertRaises(FileNotFoundError):study.evaluate(self.p,{},out,study.sha(raw))

    def test_alternatives_and_ring_priority(self):
        rows=[dict(kind='input',conformer=1),dict(kind='input',conformer=2,ringRms=.32,shapeRms=1),
              dict(kind='input',conformer=3,ringRms=.1,shapeRms=2),dict(kind='tautomer',conformer=1)]
        self.assertEqual(model.choose(rows,'protonation')[1],'tautomer')
        self.assertEqual(model.choose(rows,'conformation')[0],rows[1])
        self.assertEqual(model.choose(rows[:1],'tautomer'),(rows[0],'unchanged'))

    def test_site_screen_does_not_rank_by_interaction_energy(self):
        def pose(k,d):
            return dict(valid=True,strain=0.,vina=-7,key=k,sites=[dict(kind='water',distance=d,interaction=1000)])
        a,b=pose('a',2.34),pose('b',2.36)
        self.assertEqual(model.order([a,b],False),['a','b'])
        self.assertEqual(model.order([a,b],True),['b','a'])
        a['sites'][0].update(kind='zinc',distance=1.75)
        self.assertTrue(model.screened(a))
        a['strain']=None
        self.assertFalse(model.screened(a))

    @unittest.skipUnless(importlib.util.find_spec('rdkit'),'Docking environment required')
    def test_evaluate_every_pose_and_explicit_sites(self):
        data=study.material(self.p)
        computed=study.evaluate(self.p,data,study.STUDY/'predictions',self.r['trialHash'])
        self.assertEqual(study.verify(computed),self.r)
        for label,code in [('zinc','1NDW'),('water','5KGD')]:
            sites=model.environment(data[code])
            self.assertEqual(sites[0][0],label)
            self.assertEqual(sites[0][1].GetNumAtoms(),1 if label=='zinc' else 3)


if __name__=='__main__':
    unittest.main()

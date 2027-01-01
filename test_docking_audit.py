"""Geometry-only audit regression checks. The full search is a separate Scheduler job."""
from pathlib import Path
import copy
import json
import tempfile
import unittest

import numpy as np
import studio_recovery as frozen
import studio_docking_audit as audit
import studio_comparison_study as examples
from studio_ligand_audit import geometry, sample


class DiagnosticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan=frozen.plan()
        cls.sources=frozen.dataset(cls.plan)
        cls.reference=json.loads((examples.WORK/'docking-audit-reference.json').read_bytes())

    def test_frozen_original_and_case_accounting(self):
        audit.verify(self.reference)
        original=json.loads((frozen.ROOT/'results.json').read_bytes())
        tested=[]
        for prev,row in zip(original['rows'],self.reference['rows'],strict=True):
            self.assertEqual(prev['code'],row['code'])
            for a,b in zip(prev['attempts'],row['attempts'],strict=True):
                self.assertEqual([p['rmsd'] for p in a['poses']],[p['rmsd'] for p in b['original']['picks']])
                if row['split']=='test':
                    tested.append(b)
        self.assertEqual(len(tested),12)
        self.assertEqual(sum(not a['original']['near'] for a in tested),11)
        self.assertEqual(sum(a['original']['first']<=2 for a in tested),0)
        self.assertEqual(sum(a['revised']['first']<=2 for a in tested),2)

    def test_invalid_picks_cannot_disappear_from_report(self):
        for change in [lambda rows:rows.pop(),lambda rows:rows[2]['attempts'].pop(),
                       lambda rows:rows[3]['attempts'][0]['original'].update(first=1),
                       lambda rows:rows[4]['pocket']['control'].update(ranks=[]),
                       lambda rows:rows[4]['pocket'].update(hits=99)]:
            r=copy.deepcopy(self.reference)
            change(r['rows'])
            with self.assertRaises(ValueError):
                audit.verify(r)

    def test_rank_versus_coverage(self):
        trial=dict(picks=[2],warnings=[],trials=[
            dict(id=1,score=-1.,rmsd=1.,initial={'rmsd':1.}),
            dict(id=2,score=1.,rmsd=4.,initial={'rmsd':6.})])
        compare=lambda: audit.diagnose(trial,lambda t:t['rmsd'],2)
        self.assertEqual(compare()['diagnosis'],'Near pose outside retained set')
        trial['picks']=[2,1]
        self.assertEqual(compare()['diagnosis'],'Near pose returned below rank 1')
        trial['trials'][0]['rmsd']=3.
        self.assertEqual(compare()['diagnosis'],'Near start lost during refinement')
        trial['trials'][0]['initial']['rmsd']=4.
        self.assertEqual(compare()['diagnosis'],'No sample within 2 Å')
        self.assertEqual(audit.diagnose({'reason':'Unavailable'},None,2),{'reason':'Unavailable'})

    def test_rigid_ligand_mapping_and_original_ranks(self):
        for code in ['1STP','2DRI']:
            d=self.sources[code]
            result=sample(d,127)
            saved=next(c for c in self.reference['rows'] if c['code']==code)
            self.assertEqual(result['picks'],[p['id'] for p in saved['attempts'][0]['original']['picks']])
            for trial in result['trials']:
                self.assertAlmostEqual(np.linalg.det(trial['rotation']),1.,places=9)
        d=copy.deepcopy(self.sources['1STP'])
        d['ligand']['C1']=[float('nan')]*3
        with self.assertRaises(ValueError):
            geometry(d)

    def test_pocket_centers_use_unbound_coordinates_only(self):
        pockets=audit.find_pockets(self.sources)
        refs=frozen.dataset(self.plan,True)
        for row in self.reference['rows']:
            key=row['code']
            if row['track']=='ligand':
                control=audit.pocket_result(self.sources[key],refs[key],pockets[key])
                self.assertEqual(control['distances'],row['pocket']['distances'])
                self.assertEqual(control['control']['ranks'],[])
                self.assertEqual(control['control']['clashes'],8 if key=='2DRI' else 0)

    def test_frozen_manifest_rejects_dropped_trial_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            (folder/'audit-inputs.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'manifest changed'):
                audit.evaluate(self.plan,self.sources,folder,'0'*64)

    def test_geometry_and_literature_panels(self):
        panels=examples.build(self.reference)['panels']
        self.assertEqual({p['kind'] for p in panels},{'energy','aggregation','binding','stability','pocket','scaffold','recovery'})
        calibration=panels[-1]['cases']
        test=[c for c in calibration if c['split']=='test']
        self.assertEqual(len(test),12)
        self.assertEqual(sum(c['observed'] for c in test),2)
        # Test outcomes are never used to set the forecast.
        altered=copy.deepcopy(self.reference)
        for c in altered['rows']:
            if c['split']=='test':
                for a in c['attempts']:
                    a['revised']['first']=0
        self.assertEqual([c['confidence'] for c in calibration],
                         [c['confidence'] for c in examples.calibration(altered)['cases']])


if __name__=='__main__':
    unittest.main()

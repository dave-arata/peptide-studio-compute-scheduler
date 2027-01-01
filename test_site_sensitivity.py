"""Public development-only controls, no Vina processes or model downloads."""
from importlib.util import find_spec
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_site_sensitivity as sensitivity

RD = all(find_spec(s) for s in ('numpy','rdkit'))


class SiteChecks(unittest.TestCase):
    def test_catalog_protocol(self):
        s, = sensitivity.specs()
        self.assertEqual((s['resource'],s['env'],s['id']), ('cpu','dock',sensitivity.KIND))
        sensitivity.validate(s['id'],dict(protocol=sensitivity.LABEL))
        for p in [{},dict(protocol='custom'),dict(protocol=sensitivity.LABEL,file='external')]:
            with self.assertRaises(ValueError):
                sensitivity.validate(s['id'],p)

    def test_site_flags_are_independent(self):
        p = dict(valid=True,strain=10,sites=[dict(kind='water',distance=2.34),dict(kind='zinc',distance=1.75)])
        self.assertEqual([sensitivity.eligible(p,v) for v in sensitivity.SITES.values()],[True,False,True,False])
        p['sites'][0]['distance'] = 2.35
        p['sites'][1]['distance'] = 1.74
        self.assertEqual([sensitivity.eligible(p,v) for v in sensitivity.SITES.values()],[True,True,False,False])
        for change in [dict(strain=None),dict(strain=11),dict(valid=False)]:
            self.assertFalse(sensitivity.eligible(dict(p,**change),()))

    def test_reproduce_archived_prepared_order(self):
        rows = sensitivity.archived()['rows']
        for row in rows:
            for t in row['attempts']:
                controls = sensitivity.site_choices(row,t)
                self.assertEqual(controls[-1]['first'], t['orders']['prepared'][0])
                self.assertLessEqual(controls[-1]['passes'], controls[0]['passes'])
                if not row['waters']:
                    self.assertFalse(controls[1]['changedFromDry'])
                if not row['ions']:
                    self.assertFalse(controls[2]['changedFromDry'])
        t = rows[0]['attempts'][0]
        t['orders']['prepared'].reverse()
        with self.assertRaises(ValueError):
            sensitivity.site_choices(rows[0],t)

    @unittest.skipUnless(RD,'Use the docking environment.')
    def test_flexible_ring_controls_pair_every_state_and_seed(self):
        from rdkit import Chem
        protocol = sensitivity.study.protocol()
        src = sensitivity.study.material(protocol)['4C9X']
        ref = sensitivity.study.material(protocol,True)['4C9X']
        calls = []
        def stub(mol,seed,n):
            calls.append((Chem.MolToSmiles(mol),seed,n))
            return []
        with patch.object(sensitivity,'sample',side_effect=stub):
            rows = sensitivity.shapes('4C9X',src,ref,protocol['seeds'])
        self.assertGreater(len(calls),3)
        self.assertEqual(len(rows),len(calls))
        for state in {s for s,_,_ in calls}:
            self.assertEqual([n for s,n,_ in calls if s==state], [149,401,613])
        self.assertTrue(all(n==48 for _,_,n in calls))
        self.assertTrue(all(r['prefixBestRing'] is None for r in rows))

    @unittest.skipUnless(RD,'Use the docking environment.')
    def test_weight_sensitivity_and_report(self):
        with tempfile.TemporaryDirectory() as td,patch.object(sensitivity,'sample',return_value=[]):
            out=Path(td)
            sensitivity.run(sensitivity.KIND,dict(protocol=sensitivity.LABEL),out)
            report=json.loads((out/'sensitivity.json').read_bytes())
            self.assertEqual(len(report['sites']),48)
            if report['predictions']:
                self.assertEqual(len(report['weights']),24)
                for a in report['weights']:
                    self.assertIn(a['assumedAlternativeWeight'],sensitivity.WEIGHTS)
                    self.assertTrue(0<=a['support']<=1)
            self.assertEqual(report['summary']['siteChoices']['both']['recovered'],1)
            self.assertIn('remain untested',(out/'report.md').read_text(encoding='utf8'))


if __name__=='__main__':
    unittest.main()

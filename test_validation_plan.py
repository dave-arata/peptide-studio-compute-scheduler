"""Preview the portable CPU check without starting a worker or using the live queue."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_queue as q
from test_campaigns import call


class ValidationPlanTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q, 'HOME', root / 'queue'))
        self.enterContext(patch.object(q.studio_pdb, 'CACHE', root / 'cache'))
        self.enterContext(patch.object(q, 'PY', {'main': Path(sys.executable)}))
        self.wake = self.enterContext(patch.object(q, 'wake'))
        path = Path(__file__).parent / 'examples' / 'cpu-validation.pscampaign'
        self.plan = json.loads(path.read_text(encoding='utf-8'))

    def test_preview_only(self):
        self.assertEqual(self.plan['targets'], ['local'])
        self.assertEqual((self.plan['computeHours'], self.plan['storageMB']), (1, 50))
        self.assertEqual([s['params'] for s in self.plan['stages']],
                         [{'mode': 'Full frozen panel'}, {'mode': 'Installation check'}])
        preview = call('preview', plan=self.plan)
        self.assertEqual((preview['computeHours'], preview['storageMB']), (.4, 20))
        stages = preview['stages']
        self.assertEqual([(s['id'], s['depends']) for s in stages],
                         [('timeMatched', []), ('routeCheck', ['timeMatched'])])
        for s in stages:
            self.assertEqual((s['name'], s['kind'], s['target'], s['gate'], s['computeHours'], s['storageMB']),
                             (s['id'], 'analysis_cpu_panel', 'local', 'verified', .2, 10))
        self.assertFalse(call('list')['runs'])
        self.wake.assert_not_called()

    def test_changed_target_requires_explicit_permission(self):
        self.plan['stages'][1]['target'] = 'ssh-test'
        with self.assertRaisesRegex(ValueError, 'outside the plan'):
            call('preview', plan=self.plan)
        self.assertFalse(call('list')['runs'])
        self.wake.assert_not_called()

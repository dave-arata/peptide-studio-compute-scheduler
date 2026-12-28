"""Offline template checks. Run in a disposable queue using the local CPU."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_devices as devices
import studio_panel as panel
import studio_queue as q
import studio_template_check as task


class TemplateCheck(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q, 'HOME', self.root / 'queue'))
        self.enterContext(patch.dict(q.PY, main=Path(sys.executable)))
        self.enterContext(patch.object(q, 'wake', side_effect=AssertionError('Unexpected wake')))
        self.params = {'mode': task.FULL}
        self.out = self.root / 'out'

    def test_registration_and_local_routing(self):
        spec = q.protocols.menu(q.catalog())[task.KIND]
        self.assertEqual(spec['module'], task.__name__)
        self.assertEqual(spec['resource'], 'cpu')
        self.assertNotIn(task.KIND, devices.REMOTE)
        with patch.object(task.shutil, 'which', return_value='node'):
            self.assertEqual(q.validate(spec, {}), self.params)
            with self.assertRaises(ValueError):
                q.validate(spec, {'mode': 'other'})
            with self.assertRaises(ValueError):
                q.validate(spec, {'file': 'local'})
            row = panel.request(q, 'request', dict(
                action='submit', kind=task.KIND, params=self.params, hold=True,
                target='local', name='Offline check'))
        with q.db() as conn:
            ticket = conn.execute(q.ROWS + ' WHERE j.id=?', (row['id'],)).fetchone()
            self.assertEqual((ticket['target'], ticket['state']), ('local', 'Held'))

    def test_missing_runtime_or_panel(self):
        with patch.object(task.shutil, 'which', return_value=None), self.assertRaisesRegex(ValueError, 'Node'):
            task.validate(task.KIND, self.params)
        with patch.object(task, 'ROOT', self.root), self.assertRaisesRegex(ValueError, 'template-study'):
            task.validate(task.KIND, self.params)
        with self.assertRaises(ValueError):
            task.validate('unrelated', self.params)

    def test_incomplete_runs_never_publish_a_report(self):
        fixture = json.loads((task.ROOT / 'template-study/result.json').read_bytes())
        fixture['loops'].pop()
        for output, error in [('{}', ValueError), (json.dumps(fixture), ValueError),
                              (subprocess.TimeoutExpired('node', 1), RuntimeError)]:
            with patch.object(task.shutil, 'which', return_value='node'), \
                    patch.object(task.subprocess, 'run') as run:
                if isinstance(output, Exception):
                    run.side_effect = output
                else:
                    run.return_value.stdout = output
                with self.assertRaises(error):
                    task.run(task.KIND, self.params, self.out)
                self.assertGreater(run.call_args.kwargs['timeout'], 0)
                if sys.platform == 'win32':
                    self.assertEqual(run.call_args.kwargs['creationflags'], subprocess.CREATE_NO_WINDOW)
                self.assertFalse((self.out / 'evaluation.json').exists())

    def test_failed_closures_are_counted_in_attempts_only(self):
        result = json.loads((task.ROOT / 'template-study/result.json').read_bytes())
        for row in result['loops']:
            row.update(first=None, closest=None, retained=0, reason='No closure')
        result['summary'].update(closed=0, firstWithin2A=0, medianFirstA=None)
        task.check_report(result)
        task.save_report(self.out, result)
        self.assertIn('0/10 attempted', (self.out / 'report.txt').read_text(encoding='utf-8'))
        result['summary']['firstWithin2A'] = 1
        with self.assertRaises(ValueError):
            task.check_report(result)

    @unittest.skipUnless(shutil.which('node'), 'Install Node.js to exercise the bundled panel')
    def test_node_rebuild_without_cached_results_and_reject_changed_coordinates(self):
        folder = self.root / 'template-study'
        shutil.copytree(task.ROOT / 'template-study', folder, ignore=shutil.ignore_patterns('result.json'))
        with patch.object(task, 'ROOT', self.root):
            task.run(task.KIND, self.params, self.out)
            result = json.loads((self.out / 'evaluation.json').read_bytes())
            counts = result['summary']
            self.assertEqual((counts['assignments'], counts['closed'], counts['firstWithin2A']), (4, 10, 8))
            self.assertAlmostEqual(counts['medianFirstA'], 0.86825, places=4)
            for name, count in [('loops.csv', 10), ('assignments.csv', 4)]:
                with (self.out / name).open(encoding='utf-8', newline='') as source:
                    self.assertEqual(len(list(csv.DictReader(source))), count)
            self.assertIn('8/10 attempted', (self.out / 'report.txt').read_text(encoding='utf-8'))
            with (folder / '1HHO.pdb').open('ab') as altered:
                altered.write(b'\n')
            with self.assertRaisesRegex(RuntimeError, 'Changed input'):
                task.run(task.KIND, self.params, self.root / 'altered')
            self.assertFalse((self.root / 'altered/evaluation.json').exists())


if __name__ == '__main__':
    unittest.main()

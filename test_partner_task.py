"""Offline partner docking contract checks with a disposable Scheduler database."""
from contextlib import ExitStack, redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_link as link
import studio_panel as panel
import studio_partner_task as partner
import studio_pdb
import studio_queue as q
from test_partner import PDB


class PartnerTask(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        stack.enter_context(patch.object(q, 'HOME', self.root))
        stack.enter_context(patch.object(studio_pdb, 'CACHE', self.root/'structures'))
        stack.enter_context(patch.dict(q.PY, main=Path(sys.executable)))
        self.wake = stack.enter_context(patch.object(q, 'wake'))
        self.settings = dict(kind='protein', mode='local', fixed='A', mobile='B',
                             fixedSites='A:1, A:2', mobileSites='B:3',
                             restraints='A:1 B:2 6', samples=16, modes=3, seed=42)

    def request(self, action='submit', **args):
        req = dict(action=action, title='Two chains', lineage='c'*64, revision=3,
                   pdb=PDB, target='local', settings=self.settings)
        return panel.request(q, 'partner', dict(req, **args))

    def submission(self):
        key = self.request()['id']
        with q.db() as c:
            row = link.one(c, key)
        params = json.loads(row['params'])
        self.assertTrue(Path(params['peptide']).is_relative_to(self.root))
        self.assertTrue(q.folder(row).is_relative_to(self.root))
        return row, params

    def test_hold_duplicate_and_retry(self):
        task = self.request()
        self.assertEqual(task['state'], 'Held')
        self.assertEqual(task['settings']['fixedSites'], ['A:1', 'A:2'])
        self.assertEqual(task['settings']['restraints'], [dict(fixed='A:1', mobile='B:2', distance=6)])
        self.assertEqual(self.request(settings=dict(self.settings, fixedSites='A:1 A:2')), task)
        history = self.request('list')
        self.assertEqual(history['jobs'], [task])
        self.assertIn('local', [d['id'] for d in history['devices']])
        self.assertNotIn('colab', [d['id'] for d in history['devices']])
        self.assertEqual(self.request('list', revision=4)['jobs'], [])
        with self.assertRaises(ValueError):
            self.request('result', job=task['id'])
        self.wake.assert_not_called()
        q.change('cancel', task['id'])
        retry = self.request()
        self.assertNotEqual(task['id'], retry['id'])
        self.assertEqual(self.request(), retry)
        self.assertEqual(retry['state'], 'Held')
        self.assertNotEqual(self.request(settings=dict(self.settings, seed=43))['id'], retry['id'])

    def test_reject_invalid_fields_before_enqueue(self):
        for edit in [dict(mobile='A'), dict(restraints='A:1 B:1 nan'), dict(mode='guided', mobileSites=''),
                     dict(restraints='A:1 B:2'), dict(seed=0), dict(extra=True)]:
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                self.request(settings=dict(self.settings, **edit))
        self.assertEqual(self.request('list')['jobs'], [])
        self.wake.assert_not_called()

    def test_input_and_manifest_are_frozen(self):
        row, p = self.submission()
        key = row['id']
        self.assertTrue(link.before(q, key, p))
        with self.assertRaises(ValueError):
            link.before(q, key, dict(p, seed=99))
        manifest = link.storage(q, row)/'manifest.json'
        original = manifest.read_bytes()
        manifest.write_bytes(original+b' ')
        with self.assertRaises(ValueError):
            link.before(q, key, p)
        with self.assertRaises(ValueError):
            self.request()
        manifest.write_bytes(original)
        Path(p['peptide']).write_text('edited')
        with self.assertRaises(ValueError):
            link.before(q, key, p)

    def test_invalid_transforms_are_rejected(self):
        row, p = self.submission()
        data = link.snapshot(q, row)
        pose = dict(score=2., rotation=[[1,0,0],[0,1,0],[0,0,1]], translation=[0,0,0])
        record = dict(digest=row['digest'], settings=partner.settings(p), version=1, start=pose)
        for edit in [dict(rotation=[[-1,0,0],[0,1,0],[0,0,1]]),
                     dict(rotation=[[1,1,0],[0,1,0],[0,0,1]]),
                     dict(translation=[0,0,float('inf')]), dict(score=float('nan'))]:
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                partner.verify(json.dumps(dict(record, poses=[dict(pose, **edit)])), data)

    def test_offline_ssh_payload(self):
        try:
            import paramiko
        except ImportError:
            self.skipTest('Requires the Scheduler SSH dependency.')
        import studio_ssh
        row, p = self.submission()
        with patch.object(studio_ssh, 'connect', side_effect=AssertionError('Offline test')):
            request, files = studio_ssh.payload(dict(kind=row['kind'], params=p))
        self.assertEqual(request['kind'], partner.TASK)
        self.assertTrue(request['prepare'])
        self.assertEqual(request['params'], dict(p, peptide='input.pdb'))
        self.assertNotIn(str(self.root), json.dumps(request))
        self.assertEqual(set(files), {'input.pdb','worker.py','studio_partner.py','studio_partner_task.py'})
        self.assertTrue(all(path.is_file() for path in files.values()))
        self.assertEqual(files['input.pdb'], Path(p['peptide']))
        self.assertEqual(files['input.pdb'].read_bytes(), PDB.encode())

    def test_cpu_result_roundtrip_and_revision_binding(self):
        try:
            import numpy
            import scipy
        except ImportError:
            self.skipTest('Requires the full Scheduler installation.')
        row, p = self.submission()
        key, out = row['id'], q.folder(row)
        out.mkdir(parents=True)
        frozen = link.before(q, key, p)
        with redirect_stdout(StringIO()):
            partner.run(row['kind'], p, out)
        link.after(q, frozen, p, out)
        with q.db(True) as c:
            q.setstate(c, key, 'Complete', 'Test complete')
        data = self.request('result', job=key)
        self.assertTrue(data['result']['poses'])
        self.assertEqual(data['result']['settings'], partner.settings(p))
        self.assertEqual(data['result']['digest'], row['digest'])
        self.assertEqual(self.request()['id'], key)
        for edit in [dict(revision=4), dict(lineage='a'*64), dict(pdb=PDB+'\n')]:
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                self.request('result', job=key, **edit)
        with (out/'design-result.json').open('ab') as f:
            f.write(b' ')
        with self.assertRaises(ValueError):
            self.request('result', job=key)
        self.wake.assert_not_called()


if __name__ == '__main__':
    unittest.main()

"""Submission receipts distinguish new tasks from edits and reused Designer jobs."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_link as link
import studio_panel as panel
import studio_pdb
import studio_queue as q


class ReceiptTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q, 'HOME', root / 'queue'))
        self.enterContext(patch.object(studio_pdb, 'CACHE', root / 'cache'))
        self.enterContext(patch.dict(q.PY, main=Path(sys.executable)))
        self.wake = self.enterContext(patch.object(q, 'wake'))
        self.pdb = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \nEND\n'
        self.file = root / 'input.pdb'
        self.file.write_bytes(self.pdb.encode())

    def test_task_editor_new_edit_and_saved_despite_wake_failure(self):
        params = dict(peptide=str(self.file), chain='', positions='', radius=4)
        req = dict(action='submit', kind='inspect', params=params, hold=True, receipt=True)
        task = panel.request(q, 'request', req)
        self.assertIs(task['created'], True)
        edited = panel.request(q, 'request', dict(req, edit=task['id'], name='Updated'))
        self.assertEqual(edited['id'], task['id'])
        self.assertIs(edited['created'], False)
        self.wake.side_effect = OSError('offline')
        saved = panel.request(q, 'request', dict(req, hold=False))
        self.assertIn('warning', saved)
        self.assertIs(saved['created'], True)

    def test_designer_only_owns_the_insert_even_with_stale_lookup(self):
        req = dict(title='Example', revision=0, identity='a'*64, digest=link.sha(self.pdb.encode()),
                   pdb=self.pdb, atoms=[], action='submit', kind='inspect', receipt=True,
                   settings=dict(positions='', radius=4))
        task = link.execute(q, req)
        self.assertIs(task['created'], True)
        self.assertEqual(task['state'], 'Held')
        match = link.execute(q, req)
        self.assertEqual(match['id'], task['id'])
        self.assertIs(match['created'], False)
        self.assertNotIn('created', link.execute(q, dict(req, receipt=False)))
        # Simulate a different process submitting between the initial lookup
        # and the authoritative lookup inside the write transaction.
        find = link.find
        with patch.object(link, 'find') as lookup:
            lookup.side_effect = lambda c, k: None if lookup.call_count == 1 else find(c, k)
            race = link.execute(q, req)
        self.assertEqual(race['id'], task['id'])
        self.assertIs(race['created'], False)
        self.assertNotIn('created', link.execute(q, dict(req, action='status')))
        self.wake.assert_not_called()
        panel.request(q, 'change', dict(id=task['id'], action='cancel'))
        retry = link.execute(q, req)
        self.assertNotEqual(retry['id'], task['id'])
        self.assertIs(retry['created'], True)

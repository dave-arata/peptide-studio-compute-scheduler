"""Exercise device placement in a temporary SQLite queue without starting a worker."""
from contextlib import ExitStack
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

import studio_devices as devices
import studio_dynamics as md
import studio_fleet as fleet
import studio_queue as q


class FleetTests(unittest.TestCase):
    key = 'a' * 32

    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        root = Path(stack.enter_context(tempfile.TemporaryDirectory()))
        stack.enter_context(patch.object(q, 'HOME', root))
        self.wake = stack.enter_context(patch.object(q, 'wake'))
        stack.enter_context(patch.object(devices, 'ask', side_effect=AssertionError('Unexpected device probe')))
        self.out = root / 'jobs' / self.key
        self.out.mkdir(parents=True)
        self.params = dict(peptide='input-a/structure.pdb', source=md.SETUP, previous='prep-a',
                           platform='CUDA', portable=True, replicas=1, interval=20,
                           production_ns=5, dt='2', stride=2)
        self.config = devices.builtin()
        self.config['node'] = dict(self.config['local'], id='node', name='Second computer', custom=True)
        with q.db(True) as c:
            q.put(c, devices.REGISTRY, json.dumps(self.config))
            q.put(c, 'probe_node', json.dumps(dict(checked=time.time(), available=True)))
            c.execute('INSERT INTO jobs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)',
                      (self.key, 1, md.MD, 'Dynamics', 'Sample', json.dumps(self.params),
                       'gpu', 1, 'Running', '', 30, 1, 1))
            c.execute('INSERT INTO routes(id,target,assigned) VALUES(?,?,?)', (self.key, 'auto', 'local'))
            fleet.set_policy(c, self.key, md.MD, self.params, 'auto', True)

    def row(self, c):
        return c.execute(q.ROWS + 'WHERE j.id=?', (self.key,)).fetchone()

    def expect(self, state, target, assigned, pending=''):
        with q.db() as c:
            row = self.row(c)
            self.assertEqual((row['state'], row['target'], row['assigned'], fleet.policy(c, self.key)['pending']),
                             (state, target, assigned, pending))

    def cloud(self):
        # Simulate a notification from an optional cloud worker. No account or CLI is used.
        with q.db(True) as c:
            c.execute("UPDATE routes SET target='colab',assigned='colab' WHERE id=?", (self.key,))
            fleet.set_policy(c, self.key, md.MD, self.params, 'colab', False)
        (self.out / 'task.json').write_text('{"target":"colab"}')

    def saved(self):
        # The transfer tests cover the receipt contents. The dispatcher gates on publication.
        (self.out / 'paused').touch()
        (self.out / 'transfer-ready.json').touch()

    def stopped(self, code):
        with q.db(True) as c:
            row = self.row(c)
            return fleet.stopped(q, c, row, code, row['assigned'], self.out)

    def test_manual_move_waits_for_checkpoint_and_release(self):
        fleet.move(q, self.key, 'node')
        self.expect('Pausing', 'auto', 'local', 'node')
        self.wake.assert_called_once()
        with self.assertRaises(ValueError):
            fleet.move(q, self.key, 'local')
        self.saved()
        self.assertTrue(self.stopped(0))
        self.expect('Queued', 'node', '')

    def test_stopped_without_handoff_does_not_release(self):
        fleet.move(q, self.key, 'node')
        (self.out / 'paused').touch()
        self.assertTrue(self.stopped(0))
        self.expect('Held', 'auto', 'local')

    def test_disconnect_queues_fastest_after_verified_stop(self):
        self.cloud()
        self.saved()
        self.assertTrue(self.stopped(76))
        self.expect('Queued', 'auto', '')
        with q.db() as c:
            self.assertTrue(fleet.policy(c, self.key)['fastest'])

    def test_disconnect_without_receipt_or_stop_stays_held(self):
        self.cloud()
        for missing in ('paused', 'transfer-ready.json', 'confirmed shutdown'):
            with self.subTest(missing=missing):
                with q.db(True) as c:
                    q.setstate(c, self.key, 'Running', '')
                    c.execute("UPDATE routes SET target='colab',assigned='colab' WHERE id=?", (self.key,))
                self.saved()
                if missing == 'confirmed shutdown':
                    (self.out / 'cloud-uncertain').touch()
                else:
                    (self.out / missing).unlink()
                self.assertTrue(self.stopped(76))
                self.expect('Held', 'colab', 'colab')
                with self.assertRaises(ValueError):
                    fleet.move(q, self.key, 'local')
                self.wake.assert_not_called()

    def test_running_nonportable_job_cannot_be_reassigned(self):
        params = dict(self.params, portable=False)
        with q.db(True) as c:
            c.execute('UPDATE jobs SET params=? WHERE id=?', (json.dumps(params), self.key))
            with self.assertRaises(ValueError):
                fleet.set_policy(c, self.key, md.MD, params, 'auto', True)
        with self.assertRaises(ValueError):
            fleet.move(q, self.key, 'node')
        self.expect('Running', 'auto', 'local')
        self.wake.assert_not_called()

    def test_running_cloud_move_can_request_stop_but_needs_confirmation(self):
        self.cloud()
        marker = self.out / 'cloud-uncertain'
        marker.touch()
        fleet.move(q, self.key, 'node')
        self.expect('Pausing', 'colab', 'colab', 'node')
        self.saved()
        marker.unlink()
        self.assertTrue(self.stopped(76))
        self.expect('Queued', 'node', '')

    def test_move_cancelled_if_cloud_stop_unconfirmed_despite_clean_exit(self):
        self.cloud()
        (self.out / 'cloud-uncertain').touch()
        fleet.move(q, self.key, 'local')
        self.saved()
        self.assertTrue(self.stopped(0))
        self.expect('Held', 'colab', 'colab')

    def test_disconnect_during_user_pause_stays_paused(self):
        self.cloud()
        q.change('pause', self.key)
        self.saved()
        self.assertTrue(self.stopped(76))
        self.expect('Paused', 'colab', 'colab')
        fleet.move(q, self.key, 'local')
        self.expect('Paused', 'local', '')

    def test_cancellation_wins_over_pending_move_and_fallback(self):
        self.cloud()
        fleet.move(q, self.key, 'local')
        q.change('cancel', self.key)
        self.saved()
        # The outer dispatcher owns the final Cancelled state.
        self.assertFalse(self.stopped(76))
        self.expect('Cancelling', 'colab', 'colab')

    def test_rate_groups_follow_preparation_across_designer_requests(self):
        with q.db(True) as c:
            row = self.row(c)
            def sample(**changes):
                old = dict(row, assigned='node', params=json.dumps(dict(self.params, **changes)))
                fleet.record(c, old, 'Run 1, 20 ps, 50.0 ns/day')
            for _ in range(2):
                sample(previous='prep-b')
                sample(stride=4)
            sample(peptide='input-b/structure.pdb')
            self.assertEqual(fleet.speeds(c, row), {})
            sample(peptide='input-c/structure.pdb', production_ns=10)
            self.assertAlmostEqual(fleet.speeds(c, row)['node'], 50)
            self.assertEqual(fleet.rank(c, row, ['local', 'node']), ['node', 'local'])
            c.execute('UPDATE throughput SET updated=0')
            self.assertEqual(fleet.speeds(c, row), {})

    def test_faster_device_requires_margin_cooldown_and_free_lane(self):
        with q.db(True) as c:
            row = self.row(c)
            for _ in range(2):
                fleet.record(c, row, '20 ps, 100.0 ns/day')
                fleet.record(c, dict(row, assigned='node'), '20 ps, 119.0 ns/day')
            self.assertFalse(fleet.consider(c, row, set(), self.config))
            fleet.record(c, dict(row, assigned='node'), '40 ps, 160.0 ns/day')
            c.execute('UPDATE placement SET since=?', (time.time() - 30,))
            self.assertFalse(fleet.consider(c, row, set(), self.config))
            c.execute('UPDATE placement SET since=?', (time.time() - 180,))
            self.assertFalse(fleet.consider(c, row, {('node', 'gpu')}, self.config))
            self.assertFalse(fleet.consider(c, dict(row, pct=95), set(), self.config))
            self.assertTrue(fleet.consider(c, row, {('node', 'cpu')}, self.config))
        self.expect('Pausing', 'auto', 'local', 'auto')
        self.saved()
        self.assertTrue(self.stopped(0))
        self.expect('Queued', 'auto', '')
        with q.db() as c:
            chosen, _ = devices.route(c, self.row(c), set())
            self.assertEqual(chosen['id'], 'node')


if __name__ == '__main__':
    unittest.main()

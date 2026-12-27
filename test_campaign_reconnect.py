"""Offline SSH loss rehearsal. Only the transport, desktop worker and clock are fakes."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

import studio_campaigns as plans
import studio_devices as devices
import studio_dispatch as dispatch
import studio_queue as q
import studio_ssh as ssh
from test_campaigns import call


class ReconnectTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q, 'HOME', root / 'queue'))
        self.enterContext(patch.object(q.studio_pdb, 'CACHE', root / 'cache'))
        self.enterContext(patch.object(q, 'PY', {'main': Path(sys.executable)}))
        self.enterContext(patch.object(q, 'wake'))
        registry = devices.builtin()
        self.device = dict(registry['local'], id='ssh-test', name='Offline test',
                           user='test', host='worker.invalid', fingerprint='SHA256:'+'a'*43)
        registry[self.device['id']] = self.device
        self.enterContext(patch.object(devices, 'registry', return_value=registry))
        self.enterContext(patch.object(devices, 'route', return_value=(self.device, '')))
        self.proc = self.enterContext(patch.object(dispatch.sp, 'Popen'))
        self.connect = self.enterContext(patch.object(ssh, 'connect'))
        self.stage = self.enterContext(patch.object(ssh, 'stage'))
        self.launch = self.enterContext(patch.object(ssh, 'launch'))
        self.clock = self.enterContext(patch.object(ssh, 'time'))
        self.clock.monotonic.return_value = 0
        fixture = Path(__file__).parent / 'examples' / 'cpu-validation.pscampaign'
        plan = json.loads(fixture.read_bytes())
        plan['targets'].append(self.device['id'])
        plan['stages'][0]['target'] = self.device['id']
        preview = call('preview', plan=plan)
        self.run_id = call('launch', plan=plan, token=preview['token'])['id']
        self.active = {}
        dispatch.tick(self.active)
        self.proc.assert_called_once()
        self.job, = self.active
        self.out = q.folder(dict(id=self.job))
        self.ticket = json.loads((self.out / 'task.json').read_bytes())
        self.assertEqual(self.ticket['target'], self.device['id'])
        self.assertEqual(self.ticket['id'], self.job)
        self.blob = b'{"fixture":"transport check only"}'
        self.result = self.out / 'evaluation.json'

    def stages(self, count):
        plans.advance(q)
        run, = call('list')['runs']
        self.assertEqual(run['id'], self.run_id)
        a, b = run['stages']
        self.assertEqual(a['taskId'], self.job)
        self.assertEqual(bool(b['taskId']), count == 2)
        with q.db() as conn:
            self.assertEqual(conn.execute('SELECT count(*) FROM jobs').fetchone()[0], count)
        return a, b

    def finish(self, code):
        self.proc.return_value.poll.return_value = code
        dispatch.tick(self.active)
        self.assertFalse(self.active)
        self.proc.assert_called_once()

    def disconnect(self, corrupt=False):
        clients = [Mock() for _ in range(3)]
        self.connect.side_effect = clients

        def read(client, path):
            # The real transport persists the token before launching the worker.
            self.launch.assert_called_once()
            _, folder, token = self.launch.call_args.args
            record = json.loads((self.out / 'ssh-session.json').read_bytes())
            self.assertEqual((record['folder'], record['run']), (folder, token))
            self.assertTrue(record['active'])
            if path == folder + '/status.json':
                if client == 0 and clients[client].read.call_count > 1:
                    raise EOFError('offline mid-run')
                done = client > 0
                files = {'evaluation.json': [len(self.blob), 1, sha256(self.blob).hexdigest()]}
                return json.dumps(dict(run=token, state='done' if done else 'running',
                                       heartbeat=client+1, progress=100 if done else 30,
                                       files=files if done else {})).encode()
            self.assertEqual(path, folder + '/out/evaluation.json')
            if client == 1:
                raise EOFError('offline during transfer')
            return self.blob[:-1] + b'!' if corrupt else self.blob

        for i, pc in enumerate(clients):
            pc.read.side_effect = lambda path, i=i: read(i, path)

        def pulse(delay):
            self.assertLessEqual(self.clock.sleep.call_count, 3)
            self.assertFalse(self.result.exists())
            a, b = self.stages(1)
            self.assertEqual((a['state'], b['state']), ('Running', 'Waiting'))

        self.clock.sleep.side_effect = pulse
        try:
            ssh.run(self.out, 'run')
        finally:
            self.assertEqual([c.args[0] for c in self.clock.sleep.call_args_list], [4, 12, 12])
            self.assertEqual(self.connect.call_count, 3)
            for pc in clients:
                pc.close.assert_called_once()
            self.stage.assert_called_once()
            self.launch.assert_called_once()

    def test_same_worker_and_one_successor(self):
        self.disconnect()
        self.assertEqual(self.result.read_bytes(), self.blob)
        self.finish(0)
        a, b = self.stages(2)
        self.assertEqual((a['state'], b['state']), ('Complete', 'Queued'))
        self.assertNotEqual(self.job, b['taskId'])
        for _ in range(3):
            self.assertEqual(self.stages(2)[1]['taskId'], b['taskId'])
        self.result.write_bytes(b'changed after verification')
        self.stages(2)  # Each dispatcher pulse revalidates the archive before routing.
        with q.db() as conn:
            self.assertTrue(plans.blocked(conn, b['taskId']))

    def test_corrupt_download_after_reconnect_never_releases_child(self):
        with self.assertRaisesRegex(ValueError, 'Corrupt download'):
            self.disconnect(corrupt=True)
        self.assertFalse(self.result.exists())
        self.finish(1)
        for _ in range(3):
            a, b = self.stages(1)
            self.assertEqual(a['state'], 'Failed')
            self.assertIn('Failed', b['reason'])


if __name__ == '__main__':
    unittest.main()

"""Offline SSH loss rehearsal. Only the transport, desktop worker and clock are fakes."""
from contextlib import redirect_stdout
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

    def tearDown(self):
        self.stop_coordinator()

    def stop_coordinator(self):
        for _,handle in self.active.values():
            if handle:
                dispatch.close(handle)
        self.active.clear()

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

    def interrupted(self):
        """Abrupt loss after a valid checkpoint and before the next heartbeat."""
        self.path='runs/PDB_1/state_0000020.chk'
        self.block='runs/PDB_1/part_0000020.npz'
        self.files={self.path:b'checkpoint',self.block:b'block'}
        self.pc=Mock()
        self.connect.return_value=self.pc

        def read(path):
            _,folder,token=self.launch.call_args.args
            if path==folder+'/status.json':
                return self.status('running',1)
            return self.files[path.removeprefix(folder+'/out/')]

        self.pc.read.side_effect=read
        self.clock.sleep.side_effect=KeyboardInterrupt
        with (self.out/'task.log').open('a') as stream, redirect_stdout(stream):
            with self.assertRaises(KeyboardInterrupt):
                ssh.run(self.out,'run')
        self.clock.sleep.side_effect=None
        self.assertEqual((self.out/self.path).read_bytes(),self.files[self.path])
        self.original=(self.out/'ssh-session.json').read_bytes()
        self.stop_coordinator()

    def status(self,state,heartbeat):
        _,folder,token=self.launch.call_args.args
        files={k:[len(v),0,sha256(v).hexdigest()] for k,v in self.files.items()}
        return json.dumps(dict(run=token,state=state,heartbeat=heartbeat,
                               progress='PROGRESS 30 Saved fixture',files=files)).encode()

    def test_restart_during_outage_keeps_checkpoint_and_waits_for_verified_result(self):
        self.interrupted()
        dispatch.tick(self.active)
        self.assertEqual(self.proc.call_args.args[0][-1],'attach')
        self.proc.return_value.poll.return_value=None
        self.files['evaluation.json']=self.blob
        pending=['offline']*25+['connected']
        when=[0]
        self.clock.monotonic.side_effect=lambda:when[0]
        self.connect.side_effect=lambda d: self.pc if pending.pop(0)=='connected' else self.offline()

        def read(path):
            _,folder,token=self.launch.call_args.args
            if path==folder+'/status.json':
                return self.status('done',2)
            self.assertEqual(path,folder+'/out/evaluation.json')
            return self.blob

        def pulse(delay):
            when[0]+=delay
            if when[0] in (12,300):
                dispatch.tick(self.active)
                a,b=self.stages(1)
                self.assertIn('SSH disconnected',a['reason'])
                self.assertEqual(a['state'],'Running')
                self.assertEqual(b['state'],'Waiting')
                self.assertEqual((self.out/self.path).read_bytes(),self.files[self.path])

        self.pc.read.side_effect=read
        self.clock.sleep.side_effect=pulse
        with (self.out/'task.log').open('a') as stream, redirect_stdout(stream):
            ssh.run(self.out,'attach')
        self.assertEqual(when[0],300)
        self.assertEqual(self.result.read_bytes(),self.blob)
        self.assertEqual((self.out/'ssh-session.json').read_bytes(),self.original)
        self.proc.return_value.poll.return_value=0
        dispatch.tick(self.active)
        a,b=self.stages(2)
        self.assertEqual((a['state'],b['state']),('Complete','Queued'))
        self.assertEqual(self.proc.call_count,2)
        self.stage.assert_called_once()
        self.launch.assert_called_once()

    @staticmethod
    def offline():
        raise EOFError('Disconnected')

    def test_attach_never_stages_if_lease_missing_changed_or_inactive(self):
        self.interrupted()
        self.connect.reset_mock()
        lease=self.out/'ssh-session.json'
        for change in [None,dict(run='1'*32),dict(folder='jobs/'+'2'*32),dict(active=False)]:
            if change is None:
                lease.unlink()
            else:
                lease.write_text(json.dumps(dict(json.loads(self.original),**change)))
            with self.assertRaises(ssh.Unconfirmed):
                ssh.run(self.out,'attach')
        self.connect.assert_not_called()
        self.launch.assert_called_once()
        self.stage.assert_called_once()

    def test_progress_timeout_excludes_long_network_gap(self):
        self.interrupted()
        self.pc.read.side_effect=[self.status('running',1),EOFError('outage'),
                                  self.status('running',1),self.status('done',2)]
        self.clock.monotonic.side_effect=[0,7200,7204]
        ssh.run(self.out,'attach')
        self.launch.assert_called_once()
        self.stage.assert_called_once()

    def test_worker_stall_with_reachable_host_blocks_campaign(self):
        self.interrupted()
        dispatch.tick(self.active)
        self.pc.read.side_effect=[self.status('running',1)]*2
        self.clock.monotonic.side_effect=[0,181]
        with (self.out/'task.log').open('a') as stream, redirect_stdout(stream):
            with patch.object(sys,'argv',['studio_ssh.py','attach',str(self.out)]):
                with self.assertRaises(SystemExit) as exception:
                    ssh.main()
        self.assertEqual(exception.exception.code,78)
        self.proc.return_value.poll.return_value=78
        dispatch.tick(self.active)
        for _ in range(2):
            a,b=self.stages(1)
            self.assertEqual(a['state'],'Blocked')
            self.assertIn('Worker heartbeat unchanged',a['reason'])
            self.assertEqual(b['state'],'Waiting')
        self.assertTrue((self.out/self.path).exists())
        self.launch.assert_called_once()

    def test_mismatched_worker_does_not_receive_stop_request(self):
        self.interrupted()
        (self.out/'pause.request').touch()
        self.pc.read.side_effect=[b'{"run":"wrong"}']*2
        self.clock.monotonic.side_effect=[0,121]
        with patch.object(ssh,'upload') as upload:
            with self.assertRaisesRegex(ssh.Unconfirmed,'missing or replaced'):
                ssh.run(self.out,'attach')
            upload.assert_not_called()
        self.launch.assert_called_once()

    def test_remote_worker_failure_and_transport_failure_remain_distinct(self):
        self.interrupted()
        self.pc.read.side_effect=[json.dumps(dict(run=json.loads(self.original)['run'],heartbeat=2,
                                  state='failed',error='Invalid source data',progress='PROGRESS 2',files={}))]
        with self.assertRaisesRegex(RuntimeError,'Invalid source data') as caught:
            ssh.run(self.out,'attach')
        self.assertNotIsInstance(caught.exception,ssh.Unconfirmed)
        self.connect.side_effect=ssh.paramiko.AuthenticationException('test only')
        with self.assertRaisesRegex(ssh.Unconfirmed,'connection no longer verified'):
            ssh.run(self.out,'attach')
        self.launch.assert_called_once()

    def test_changed_registration_cannot_take_over_remote_job(self):
        self.interrupted()
        self.device['fingerprint']='SHA256:'+'b'*43
        dispatch.tick(self.active)
        self.assertFalse(self.active)
        a,b=self.stages(1)
        self.assertIn('registered SSH device changed',a['reason'])
        self.assertEqual(a['state'],'Blocked')
        self.proc.assert_called_once()
        self.launch.assert_called_once()

    def test_stop_intent_preserved_on_monitor_restart(self):
        self.interrupted()
        with q.db(True) as con:
            q.setstate(con,self.job,'Cancelling','Stopping')
        dispatch.tick(self.active)
        self.assertEqual(self.proc.call_args.args[0][-1],'attach')
        self.assertTrue((self.out/'cancel.request').exists())
        self.pc.read.side_effect=[self.status('running',2),self.status('paused',3)]
        with patch.object(ssh,'upload') as upload:
            ssh.run(self.out,'attach')
            upload.assert_called_once()
        self.proc.return_value.poll.return_value=0
        dispatch.tick(self.active)
        a,b=self.stages(1)
        self.assertEqual(a['state'],'Cancelled')
        self.assertFalse(b['taskId'])
        self.launch.assert_called_once()

    def test_acknowledgement_lost_does_not_trigger_second_launch(self):
        self.launch.side_effect=EOFError('lost response')
        self.files={'evaluation.json':self.blob}
        pc=Mock()
        self.connect.return_value=pc
        pc.read.side_effect=lambda path: self.status('done',1) if path.endswith('status.json') else self.blob
        ssh.run(self.out,'run')
        self.assertEqual(self.result.read_bytes(),self.blob)
        self.launch.assert_called_once()
        self.stage.assert_called_once()

    def test_superseded_state_keeps_previous_prefix_intact(self):
        self.interrupted()
        self.files['runs/PDB_1/state_0000040.chk']=b'newer checkpoint'
        new='runs/PDB_1/part_0000040.npz'
        self.files[new]=b'newer block'
        del self.files[self.path]
        known={self.path:sha256(b'checkpoint').hexdigest()}
        self.pc.read.side_effect=FileNotFoundError('retired')
        self.assertFalse(ssh.synchronize(self.pc,'jobs/fixture',self.out,
                                         json.loads(self.status('running',2)),known))
        self.assertEqual((self.out/self.path).read_bytes(),b'checkpoint')
        self.assertFalse((self.out/new).exists())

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

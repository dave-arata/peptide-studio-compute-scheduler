"""Offline campaign tests, with isolated SQLite queues, inputs, caches and outputs."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_queue as q
import studio_campaigns as plans
from test_complex import dimer


def stage(sid='a',kind='inspect',depends=(),gate='verified',**params):
    return dict(id=sid,name='Test '+sid,kind=kind,params=params,target='local',
                depends=list(depends),gate=gate,computeHours=.25,storageMB=5)


def plan(*stages):
    return dict(version=1,name='Two structures',computeHours=4,storageMB=100,targets=['local'],stages=list(stages))


def call(op,**kwargs):
    return q.request(dict(action='plans',op=op,**kwargs))


class CampaignTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        for obj,key,value in [(q,'HOME',self.root/'queue'),(q.studio_pdb,'CACHE',self.root/'cache'),
                              (q,'PY',{'main':Path(sys.executable)}),(q,'wake',lambda:None)]:
            hook=patch.object(obj,key,value)
            hook.start()
            self.addCleanup(hook.stop)
        self.pdb=self.root/'dimer.pdb'
        self.pdb.write_text(dimer()[0])
        self.a=stage(peptide=str(self.pdb))
        self.b=stage('b',depends=['a'],peptide='@a/next.pdb')
        self.plan=plan(self.b,self.a)

    def launch(self):
        preview=call('preview',plan=self.plan)
        request=dict(plan=self.plan,token=preview['token'])
        self.key=call('launch',**request)['id']
        self.assertEqual(self.key,call('launch',**request)['id'])
        self.tick()
        return self.stages['a']['taskId']

    def tick(self):
        plans.advance(q)
        self.runinfo=call('list')['runs'][0]
        self.stages={s['id']:s for s in self.runinfo['stages']}

    def state(self,task,status):
        with q.db(True) as c:
            q.setstate(c,task,status,'')

    def write(self,key):
        out=q.folder(dict(id=key))
        out.mkdir(parents=True)
        path=out/'next.pdb'
        path.write_bytes(self.pdb.read_bytes())
        self.state(key,'Complete')
        return path

    def test_concurrent_save_retains_latest_draft(self):
        initial=call('save',plan=self.plan)
        other=dict(self.plan,name='Saved in other window')
        current=call('save',plan=other,id=initial['id'],expected=initial['updated'])
        self.assertGreater(current['updated'],initial['updated'])
        with self.assertRaisesRegex(ValueError,'Draft changed'):
            call('save',plan=self.plan,id=initial['id'],expected=initial['updated'])
        self.assertEqual(call('list')['drafts'][0]['plan'],other)

    def test_inspection_comparison_only_reads_verified_summaries(self):
        import studio_structure
        self.plan=plan(self.a)
        task=self.launch()
        out=q.folder(dict(id=task))
        out.mkdir(parents=True,exist_ok=True)
        studio_structure.run(task,dict(peptide=str(self.pdb),chain='',positions='',radius=4),out)
        self.state(task,'Complete')
        self.tick()
        self.assertGreater(self.stages['a']['inspection']['residues'],0)
        self.assertIsNone(self.stages['a']['inspection']['contacts'])
        (out/'inspection.json').write_text('{"chains":2,"residues":7,"atoms":44,"contacts":1}')
        self.assertIsNone(call('list')['runs'][0]['stages'][0]['inspection'])

    def test_draft_preview_and_stale_inputs(self):
        uid=call('save',plan=self.plan)['id']
        self.plan['name']='Another structure'
        call('save',id=uid,plan=self.plan)
        self.assertEqual(call('list')['drafts'][0]['plan'],self.plan)
        preview=call('preview',plan=self.plan)
        self.assertEqual([s['id'] for s in preview['stages']],['a','b'])
        self.assertEqual((preview['computeHours'],preview['storageMB']),(.5,10))
        self.assertFalse(call('list')['runs'])
        self.pdb.write_text(dimer()[0]+'\n')
        with self.assertRaisesRegex(ValueError,'changed'):
            call('launch',plan=self.plan,token=preview['token'])

    def test_invalid_plans(self):
        for change in [dict(version=2),dict(computeHours=.3),dict(storageMB=1),dict(targets=['auto'])]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                call('preview',plan=dict(self.plan,**change))
        for new in [dict(self.a,depends=['b']),dict(self.a,depends=['unknown']),dict(self.a,kind='unknown'),
                    dict(self.a,params=dict(peptide='@b/next.pdb')),dict(self.a,computeHours=0),
                    dict(self.a,params=dict(peptide=str(self.pdb),radius=-1))]:
            with self.subTest(stage=new),self.assertRaises(ValueError):
                call('preview',plan=plan(new,self.b))
        for path in ('@a/../outside','@a/C:/outside','@a//outside','@other/next.pdb'):
            with self.subTest(path=path),self.assertRaises(ValueError):
                call('preview',plan=plan(self.a,dict(self.b,params=dict(peptide=path))))
        self.a['target']='nonexistent'
        with self.assertRaises(ValueError):
            call('preview',plan=dict(self.plan,targets=['nonexistent','local']))

    def test_hold_pause_and_manual_release(self):
        first=self.launch()
        self.assertTrue(first)
        call('pause',id=self.key)
        self.tick()
        self.assertEqual(self.runinfo['state'],'Paused')
        self.assertEqual(self.stages['a']['state'],'Held')
        with self.assertRaises(ValueError):
            q.change('release',first)
        call('resume',id=self.key)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Queued')
        q.change('hold',first)
        call('pause',id=self.key)
        call('resume',id=self.key)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Held')
        q.change('release',first)
        self.tick()
        self.assertEqual(self.stages['a']['taskId'],first)
        with self.assertRaises(ValueError):
            q.submit(dict(self.a,edit=first))
        q.change('cancel',first)
        self.tick()
        self.assertFalse(self.stages['b']['taskId'])
        self.assertIn('Cancelled',self.stages['b']['reason'])

    def test_nonpausable_finish_during_pause(self):
        first=self.launch()
        self.state(first,'Running')
        self.tick()
        call('pause',id=self.key)
        self.write(first)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Awaiting checks')
        self.assertFalse(self.stages['b']['taskId'])
        call('resume',id=self.key)
        self.tick()
        self.assertTrue(self.stages['b']['taskId'])

    def test_deferred_ssh_extension(self):
        import studio_devices as devices
        import studio_dynamics as md
        registry=devices.builtin()
        registry['ssh-test']=dict(registry['local'],id='ssh-test')
        a=stage(kind=md.MD,peptide=str(self.pdb))
        b=stage('b',kind=md.MD,peptide=str(self.pdb),source=md.EXTEND,previous='@a',depends=['a'])
        a['target']=b['target']='ssh-test'
        test=dict(plan(a,b),targets=['ssh-test','local'])
        with patch.object(devices,'registry',return_value=registry):
            self.assertEqual(call('preview',plan=test)['stages'][1]['target'],'ssh-test')
            b['target']='local'
            with self.assertRaisesRegex(ValueError,'original worker'):
                call('preview',plan=test)

    def test_gates_integrity_and_restart(self):
        self.a['gate']='review'
        first=self.launch()
        with self.assertRaises(ValueError):
            call('approve',id=self.key,stage='a')
        path=self.write(first)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Review')
        self.assertFalse(self.stages['b']['taskId'])
        data=path.read_bytes()
        path.write_bytes(data+b'bad')
        with self.assertRaisesRegex(ValueError,'changed'):
            call('approve',id=self.key,stage='a')
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Blocked')
        self.assertFalse(self.stages['b']['taskId'])
        path.write_bytes(data)
        self.tick()
        call('approve',id=self.key,stage='a')
        self.tick()
        second=self.stages['b']['taskId']
        self.assertTrue(second)
        path.unlink()
        self.tick()
        with q.db() as c:
            self.assertTrue(plans.blocked(c,second))
        path.write_bytes(data)
        self.tick()
        with q.db() as c:
            self.assertFalse(plans.blocked(c,second))
            self.assertEqual(c.execute('SELECT count(*) FROM jobs').fetchone()[0],2)
        self.state(second,'Running')
        path.unlink()
        self.tick()
        self.assertEqual(self.stages['b']['state'],'Running')
        self.assertIn('Validation is blocked',self.stages['b']['reason'])
        path.write_bytes(data)
        self.write(second)
        self.tick()
        self.assertEqual(self.runinfo['state'],'Complete')
        self.assertEqual(self.runinfo['progress'],100)
        self.assertFalse(plans.advance(q))

    def test_parallel_stages_and_analysis_progress(self):
        analysis=stage('b',kind='analysis_contacts',depends=['a','c'],source='PDB structure',
                       peptide='@a/next.pdb',site_a='A:1',site_b='A:2')
        self.plan=plan(self.a,analysis,stage('c',peptide=str(self.pdb),gate='complete'))
        first=self.launch()
        independent=self.stages['c']['taskId']
        self.assertTrue(independent)
        self.write(first)
        self.tick()
        self.assertFalse(self.stages['b']['taskId'])
        self.state(independent,'Complete')
        self.tick()
        task=self.stages['b']['taskId']
        self.assertTrue(task,self.stages['b']['reason'])
        self.state(task,'Running')
        with q.db(True) as c:
            c.execute('UPDATE jobs SET pct=25 WHERE id=?',(task,))
        self.tick()
        self.assertEqual(self.stages['b']['analysis'],'Running · 25%')
        self.assertEqual(self.stages['b']['worker'],'local')
        self.assertEqual(self.runinfo['progress'],75)

    def test_empty_archive_and_missing_reference(self):
        first=self.launch()
        out=q.folder(dict(id=first))
        out.mkdir(parents=True)
        (out/'task.log').write_text('Routine queue metadata')
        self.state(first,'Complete')
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Blocked')
        self.assertIn('No nonempty',self.stages['a']['reason'])
        (out/'different.pdb').write_bytes(self.pdb.read_bytes())
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Complete')
        self.assertEqual(self.stages['b']['state'],'Blocked')
        self.assertIn('@a/next.pdb',self.stages['b']['reason'])

    def test_atomic_submit_rollback(self):
        with patch.object(plans,'attach',side_effect=ValueError('crash before link')):
            self.assertFalse(self.launch())
        with q.db() as c:
            self.assertEqual(c.execute('SELECT count(*) FROM jobs').fetchone()[0],0)
        self.tick()
        self.assertTrue(self.stages['a']['taskId'])
        with q.db() as c:
            self.assertEqual(c.execute('SELECT count(*) FROM jobs').fetchone()[0],1)

    def test_global_pause_and_frozen_start(self):
        q.change('pauseQueue','')
        self.assertFalse(self.launch())
        self.pdb.write_text(dimer()[0]+'\n')
        q.change('startQueue','')
        self.tick()
        self.assertIn('changed',self.stages['a']['reason'])
        self.assertFalse(self.stages['a']['taskId'])

    def md(self,portable,replicas=1):
        try:
            import numpy as np
        except ImportError:
            self.skipTest('NumPy required for trajectory fixtures')
        params=dict(peptide=str(self.pdb),chain='*',platform='CPU',threads=1,eq_ps=0,strong_ps=0,weak_ps=0,
                    production_ns=.006,interval=2,stride=1,portable=portable,first=1,replicas=replicas)
        self.plan=plan(stage(kind='md_dynamics',**params),self.b)
        key=self.launch()
        out=q.folder(dict(id=key))
        run=out/'runs'/'PDB_1'
        model=out/'models'/'PDB'
        run.mkdir(parents=True)
        model.mkdir(parents=True)
        for name in ['system.xml','start_nm.npy','protein.pdb']:
            (model/name).write_bytes(b'fixture')
        system=plans._filehash(model/'system.xml')
        (model/'model.json').write_text(json.dumps(dict(system_sha256=system,nprotein=3)))
        pins={p.name:plans._filehash(p) for p in model.iterdir()}
        (model/'integrity.json').write_text(json.dumps(pins))
        np.savez(run/'part_0000002.npz',system=system,time_ps=[1,2],xyz_nm=np.zeros((2,3,3)))
        if portable:
            (run/'state_0000002.xml.gz').write_bytes(b'portable')
        (run/'state_0000002.chk').write_bytes(b'native')
        self.state(key,'Running')
        self.tick()
        self.assertIn('2 ps',self.stages['a']['checkpoint'])
        return key,run

    def test_latest_replica_beats_largest_time(self):
        _,run=self.md(False,replicas=2)
        import numpy as np
        second=run.parent/'PDB_2'
        second.mkdir()
        with np.load(run/'part_0000002.npz',allow_pickle=False) as data:
            np.savez(run/'part_0000004.npz',system=data['system'],time_ps=[3,4],xyz_nm=data['xyz_nm'])
        (run/'state_0000004.chk').write_bytes(b'first')
        (second/'part_0000002.npz').write_bytes((run/'part_0000002.npz').read_bytes())
        (second/'state_0000002.chk').write_bytes(b'second')
        os.utime(run/'part_0000004.npz',(1_700_000_000,1_700_000_000))
        self.tick()
        self.assertIn('PDB_2 · 2 ps',self.stages['a']['checkpoint'])

    def test_interruption_same_task_once(self):
        key,_=self.md(True)
        self.state(key,'Interrupted')
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Queued')
        self.assertEqual(self.stages['a']['taskId'],key)
        self.state(key,'Interrupted')
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Blocked')
        self.assertFalse(self.stages['b']['taskId'])

    def test_changed_checkpoint_or_cancelled_worker_never_restarted(self):
        key,run=self.md(True)
        chk=run/'state_0000002.chk'
        chk.write_bytes(b'changed')
        self.state(key,'Interrupted')
        self.tick()
        self.assertIn('Changed restart state',self.stages['a']['reason'])
        self.assertFalse(self.stages['b']['taskId'])
        chk.write_bytes(b'native')
        self.state(key,'Cancelling')
        self.tick()
        self.state(key,'Interrupted')
        self.tick()
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Blocked')

    def test_native_pause_and_damaged_restart(self):
        key,run=self.md(False)
        call('pause',id=self.key)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Pausing')
        self.state(key,'Paused')
        call('resume',id=self.key)
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Queued')
        (run/'part_0000002.npz').write_bytes(b'corrupt')
        self.state(key,'Interrupted')
        self.tick()
        self.assertEqual(self.stages['a']['state'],'Blocked')
        self.assertFalse(self.stages['b']['taskId'])


if __name__=='__main__':
    unittest.main()

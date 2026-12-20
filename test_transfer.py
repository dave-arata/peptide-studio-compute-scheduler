"""Offline handoff checks. Pass --openmm for a real portable restart on one CPU."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_dynamics as md
import studio_transfer as transfer

try:
    import numpy as np
except ImportError:
    np=None


def ticket(root):
    p=dict(md._defaults(md.MD),peptide=str(root/'dimer.pdb'),chain='*',
           source=md.SETUP,previous=str(root/'preparation'),platform='CPU',threads=1,
           eq_ps=0,strong_ps=0,weak_ps=0,production_ns=.006,interval=2,stride=1,
           portable=True,first=1,replicas=1)
    return dict(id='a'*32,kind=md.MD,target='host-a',params=p)


@unittest.skipUnless(np is not None,'numpy required to verify trajectory blocks')
class TransferTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=root=Path(tmp.name)
        self.task=ticket(root)
        self.target=dict(self.task,target='host-b')
        self.run=root/'runs'/'PDB_1'
        self.run.mkdir(parents=True)
        self.model=model=root/'models'/'PDB'
        model.mkdir(parents=True)
        names=['system.xml','start_nm.npy','protein.pdb']
        for name in names:
            (model/name).write_bytes(b'fixture')
        self.system=md._sha(model/'system.xml')
        md._write(model/'model.json',dict(system_sha256=self.system,nprotein=3))
        md._write(model/'integrity.json',{k:md._sha(model/k) for k in names+['model.json']})
        self.part=self.run/'part_0000002.npz'
        np.savez(self.part,system=self.system,time_ps=[1,2],xyz_nm=np.zeros((2,3,3)))
        self.xml=self.run/'state_0000002.xml.gz'
        self.xml.write_bytes(b'portable')
        (self.run/'state_0000002.chk').write_bytes(b'native')
        (root/'paused').touch()

    def test_refuse_broken_prefix(self):
        for fields in ({'time_ps':[1,3]},{'system':'other'},{'xyz_nm':np.zeros((2,2,3))}):
            np.savez(self.part,**dict(dict(system=self.system,time_ps=[1,2],xyz_nm=np.zeros((2,3,3))),**fields))
            with self.assertRaises(ValueError):
                transfer.finish(self.root,self.task)
        self.part.rename(self.run/'part_0000004.npz')
        with self.assertRaisesRegex(ValueError,'Gap'):
            transfer.finish(self.root,self.task)
        self.assertFalse((self.root/'transfer-ready.json').exists())

    def test_refuse_changes_after_pause(self):
        transfer.finish(self.root,self.task)
        changed=dict(self.target,params=dict(self.task['params'],temp=321.))
        with self.assertRaises(ValueError):
            transfer.arrive(self.root,changed)
        for path in [self.xml,self.model/'start_nm.npy',self.part]:
            backup=path.read_bytes()
            path.write_bytes(backup+b'changed')
            with self.assertRaises(ValueError):
                transfer.arrive(self.root,self.target)
            path.write_bytes(backup)
        self.assertFalse((self.run/'arrival.json').exists())
        self.assertTrue((self.root/'transfer-ready.json').is_file())

    def test_wait_for_source_and_verify_again_on_destination(self):
        transfer.finish(self.root,self.task)
        marker=self.root/'cloud-uncertain'
        marker.touch()
        with self.assertRaises(ValueError):
            transfer.arrive(self.root,self.target)
        marker.unlink()
        session=self.root/'ssh-session.json'
        md._write(session,dict(active=True))
        with self.assertRaises(ValueError):
            transfer.arrive(self.root,self.target)
        md._write(session,dict(active=False))
        transfer.arrive(self.root,self.target)
        self.assertFalse(session.exists())
        self.assertEqual(md._portable_start(self.run,2)['end'],2)
        self.assertIsNone(md._portable_start(self.run,4))
        self.xml.write_bytes(b'changed on destination')
        with self.assertRaises(ValueError):
            md._portable_start(self.run,2)


class CpuProof(unittest.TestCase):
    @unittest.skipUnless(__name__=='__main__' and '--openmm' in sys.argv,
                         'run test_transfer.py --openmm for the isolated CPU proof')
    def test_portable_then_native_resume(self):
        from test_complex import dimer
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            task=ticket(root)
            params=task['params']
            source=Path(params['peptide'])
            source.write_bytes(dimer()[0].encode())
            md.run(md.PREP,dict(chain='*',peptide=str(source),platform='CPU',threads=1,
                               iterations=100,salt=0,padding=1.,box='cube'),params['previous'])
            out=root/'simulation'
            run=out/'runs'/'PDB_1'
            commit=md._commit

            def pause_after_block(*args,**kwargs):
                commit(*args,**kwargs)
                (out/'pause.request').touch()

            def one_block():
                with patch.object(md,'_commit',pause_after_block):
                    md.run(md.MD,params,out)
                self.assertTrue((out/'paused').is_file())
                (out/'pause.request').unlink()

            one_block()
            transfer.finish(out,task)
            first=run/'part_0000002.npz'
            digest=md._sha(first)
            destination=dict(task,target='host-b')
            transfer.arrive(out,destination)
            handoff=md._json(next(out.glob('transfers/*/handoff.json')))
            self.assertEqual((handoff['source'],handoff['destination']),('host-a','host-b'))
            arrival=handoff['runs']['PDB_1']
            self.assertEqual(md._portable_start(run,2),arrival)
            self.assertTrue(handoff['random_streams_restarted'])
            self.assertNotEqual(arrival['seed'],md._seed('PDB',1,params))
            (out/'paused').unlink()
            with patch.object(md,'_restore',side_effect=AssertionError('Used foreign checkpoint')), \
                    patch.object(md,'_load_portable',wraps=md._load_portable) as load, \
                    patch.object(md,'_context',wraps=md._context) as context:
                one_block()
                load.assert_called_once()
                self.assertEqual(context.call_args.args[1],arrival['seed'])
            self.assertEqual(md._sha(first),digest)
            transfer.finish(out,destination)
            transfer.arrive(out,destination)
            (out/'paused').unlink()
            with patch.object(md,'_restore',wraps=md._restore) as native:
                md.run(md.MD,params,out)
                native.assert_called_once()
            self.assertEqual(md._sha(first),digest)
            times=[]
            for part in sorted(run.glob('part_*.npz')):
                with np.load(part,allow_pickle=False) as data:
                    self.assertTrue(np.isfinite(data['xyz_nm']).all())
                    times.extend(data['time_ps'].tolist())
            self.assertEqual(times,list(range(1,7)))


if __name__=='__main__':
    if '--openmm' in sys.argv:
        os.environ.update(CUDA_VISIBLE_DEVICES='-1',OPENMM_CPU_THREADS='1',OMP_NUM_THREADS='1',
                          OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        sys.argv.remove('--openmm')
    unittest.main()

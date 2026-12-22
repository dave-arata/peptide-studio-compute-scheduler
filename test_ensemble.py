"""Offline reference cases for replica analysis, including a staged SSH worker."""
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

try:
    import numpy as np
except ImportError:
    np=None
import studio_ensemble as engine
import studio_queue as q

ROOT=Path(__file__).resolve().parent
WORKER=ROOT/'worker.py' if (ROOT/'worker.py').exists() else ROOT/'studio_remote'/'worker.py'


def settings(**options):
    p={f['key']:f['default'] for f in engine.specs()[0]['fields']}
    p.update(parent='a'*32)
    return dict(p,**options)


class Inputs(unittest.TestCase):
    def test_window(self):
        meta=dict(stride=2,production=60,replicas=[1,3,4])
        times,reps=engine.schedule(meta,settings(runs='3,1',skip=4,end=21,every=2))
        self.assertEqual((list(times),reps),([6,10,14,18],[1,3]))
        for opts in [dict(runs='1,1'),dict(runs='2'),dict(end=61),dict(skip=4,end=4),
                     dict(end=6),dict(every=100),dict(blocks=6,every=4)]:
            with self.assertRaises(ValueError):
                engine.schedule(meta,settings(**opts))

    def test_masks(self):
        lines=['ATOM      1  CA  GLY '+chain+number+'      1.000   2.000   1.000  1.00  0.00           C  '
               for chain,number in [('A','  21 '),('A','  21A'),('B','  21 '),(' ','  -1 ')]]
        result=engine.masks(lines,settings(partner='B:21',fit='A:21,A:21A,:-1'))
        self.assertEqual(result['fit'],[0,1,3])
        self.assertEqual(result['partner'],[2])
        self.assertEqual([r['site'] for r in result['rows']],['A:21','A:21A',':-1'])
        for opts in [dict(partner='B:21',region='B:21'),dict(fit='A:21,B:21'),
                     dict(partner='B:21A'),dict(region='A:21,A:21')]:
            with self.assertRaises(ValueError):
                engine.masks(lines,settings(**opts))

    def test_ssh_contract(self):
        req,files=engine.worker_payload(WORKER)
        self.assertEqual(set(files),{'studio_ensemble.py','studio_topology.py','studio_playback.py','studio_statistics.py','worker.py'})
        self.assertEqual(req['params'],dict(staged=True))
        with self.assertRaises(ValueError):
            q.validate(q.catalog()[engine.TASK],req['params'])


@unittest.skipIf(np is None,'numpy required for replica calculations')
class Analysis(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        p=settings(partner='B:1',cutoff=4,region='A:3,A:4',fit='A:1,A:2,A:3')
        # The fit triangle is rigid. A:4 oscillates between 2.5 and 7.5 A from B:1
        # in run 1. Both A:4 heavy atoms contact both partner atoms on a hit.
        ref=[[0,0,0],[10,0,0],[0,10,0],[0,0,2.5],[0,0,2.5],[0,0,0],[0,0,0]]
        rows=[dict(site='A:3',residue='GLY',indices=[2],ca=2),
              dict(site='A:4',residue='ALA',indices=[3,4],ca=3)]
        self.data=dict(reference=ref,fit=[0,1,2],partner=[5,6],rows=rows,ids=list(range(7)),version=1,
                       params=p,eq=4,step=4,stride=2,nprotein=7,system='fake',digest='f'*64,token='e'*64,
                       runs=[1,2],times=[2,9,2],revision=1)
        for replica,end,rel in engine.chunks(self.data):
            path=self.root/rel
            path.parent.mkdir(parents=True,exist_ok=True)
            xyz=np.array([ref,ref],dtype=float)
            if replica==1:
                xyz[1,3:5,2]+=5
            xyz[1]=xyz[1]@np.array([[0,-1,0],[1,0,0],[0,0,1]])+[10,20,30]
            np.savez(path,system='fake',time_ps=[end-2,end],xyz_nm=xyz/10)

    def calc(self,**change):
        return engine.calculate(dict(self.data,**change),self.root,lambda s:None)

    def test_rotation_translation_and_one_vote(self):
        result=self.calc()
        r1,r2=result['replicas']
        np.testing.assert_allclose(r1['rmsf'],[0,2.5],atol=1e-10)
        np.testing.assert_allclose(r2['rmsf'],0,atol=1e-10)
        self.assertEqual(r1['hits'],[0,2])
        self.assertEqual(r2['hits'],[0,4])
        self.assertEqual([b['hits'] for b in r1['blocks']],[[0,1],[0,1]])
        self.assertEqual(result['occupancy']['mean'],[0,75])
        self.assertAlmostEqual(result['occupancy']['sd'][1],25*math.sqrt(2))
        self.assertAlmostEqual(result['rmsf']['mean'][1],1.25)
        self.assertAlmostEqual(result['rmsf']['sd'][1],1.25*math.sqrt(2))

    def test_inclusive_cutoff_and_missing_sd(self):
        p=dict(self.data['params'],cutoff=2.5)
        result=self.calc(params=p,runs=[1])
        self.assertIsNone(result['occupancy']['sd'])
        self.assertEqual(result['occupancy']['mean'][1],50)
        no_pair=self.calc(partner=[],runs=[1])
        self.assertIsNone(no_pair['rmsf']['sd'])
        self.assertIsNone(no_pair['occupancy'])
        self.assertIsNone(no_pair['replicas'][0]['hits'])

    def test_artifact_integrity(self):
        result=self.calc()
        engine.write_result(self.root,result)
        raw=(self.root/engine.RESULT).read_bytes()
        info=dict(self.data,settings=self.data['params'])
        self.assertEqual(engine.verify(raw,self.root,info),result)
        path=self.root/'replicas.csv'
        with path.open(encoding='utf8') as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),14)
        self.assertEqual(rows[7]['contact_pct'],'75.0')
        self.assertEqual(rows[7]['frames'],'8')
        path.write_text('tampered')
        with self.assertRaises(ValueError):
            engine.verify(raw,self.root,info)
        with self.assertRaisesRegex(ValueError,'checksum'):
            self.calc(hashes={})
        with self.assertRaisesRegex(ValueError,'system'):
            self.calc(system='different')

    def test_staged_remote_worker_matches_local(self):
        local=self.calc()
        remote=self.root/'remote'/'jobs'/'test'
        out=remote/'out'
        out.mkdir(parents=True)
        p=self.data['params']
        req,files=engine.worker_payload(WORKER)
        with patch.object(engine,'plan',return_value=(self.data,self.root)):
            files.update(engine.remote_files(q,p,self.root))
        for rel,src in files.items():
            path=remote/rel
            path.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,path)
        (remote/'request.json').write_text(json.dumps(req))
        run=subprocess.run([sys.executable,'-B','-X','utf8','worker.py','test'],cwd=remote,
                           timeout=45,capture_output=True,text=True)
        self.assertEqual(run.returncode,0,run.stderr)
        status=json.loads((remote/'status.json').read_bytes())
        self.assertEqual(status['state'],'done',status)
        self.assertIn('replicas.csv',status['files'])
        raw=(out/engine.RESULT).read_bytes()
        result=engine.verify(raw,out,dict(self.data,settings=p))
        self.assertEqual(local,{k:result[k] for k in local})


if __name__=='__main__':
    unittest.main()

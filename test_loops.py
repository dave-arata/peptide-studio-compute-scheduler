"""Designer loop handoff, offline CPU worker and packaged SSH worker parity."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_devices as devices
import studio_link as link
import studio_loops as loops
import studio_pdb
import studio_queue as q
import studio_ssh
from test_loop_model import chain


def snapshot(pdb):
    records=[]
    for (asym,n,ic,res,name,element),s in link.atoms(pdb):
        key=[asym,n,ic,False,0,name,element,s[16].strip(),0]
        records.append(dict(key=json.dumps(key),serial=int(s[6:11]),
                            position=[float(s[i:i+8]) for i in (30,38,46)]))
    return records


class LoopTests(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',self.root/'queue'))
        self.enterContext(patch.object(studio_pdb,'CACHE',self.root/'cache'))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.enterContext(patch.object(q,'wake',side_effect=AssertionError('Unexpected dispatch')))
        self.raw,self.opts=chain()
        pdb=self.raw.decode()
        self.req=dict(title='Loop controls',revision=4,identity='d'*64,digest=link.sha(self.raw),
                      pdb=pdb,atoms=snapshot(pdb),action='submit',kind='loops',settings=self.opts)

    def submit(self,target='local'):
        job=link.execute(q,dict(self.req,target=target))
        self.assertEqual(job['state'],'Held')
        self.assertEqual(job['settings'],self.opts)
        with q.db() as c:
            row=link.one(c,job['id'])
        self.assertEqual(row['device'],'cpu')
        params=json.loads(row['params'])
        out=q.folder(row)
        out.mkdir(parents=True)
        return row,params,out

    def test_bad_plans_and_wrong_chain(self):
        for patch_plan in [dict(seed=True),dict(keep=0),dict(attempts=15),dict(attempts=4097),
                           dict(seed=-1),dict(attempts=16,keep=17),dict(seed=2**31)]:
            with self.assertRaises(ValueError):
                link.execute(q,dict(self.req,settings={**self.opts,**patch_plan}))
        for change in [lambda s:s['sites'].pop(1),lambda s:s['sites'][0]['atoms'].pop(),
                       lambda s:s['sites'][0]['atoms'][0].update(z=float('inf'))]:
            bad=deepcopy(self.opts)
            change(bad)
            with self.assertRaises(ValueError):loops.parent(self.raw,loops.settings(bad))
        first=self.raw.index(b'ATOM')
        insert=self.raw[:first+21]+b'B'+self.raw[first+22:]
        with self.assertRaises(ValueError):loops.parent(insert,self.opts)
        ter=self.raw.index(b'\n',first)+1
        with self.assertRaises(ValueError):loops.parent(self.raw[:ter]+b'TER\n'+self.raw[ter:],self.opts)

    def test_frozen_job_and_result(self):
        row,params,out=self.submit()
        self.assertEqual(row['id'],link.execute(q,self.req)['id'])
        with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        result=out/'design-result.json'
        payload=json.loads(result.read_bytes())
        previous=result.read_bytes()
        for change in [lambda d:d.update(digest='stale'),lambda d:d['settings'].update(seed=111998),
                       lambda d:d['models'][0].update(clashes=-1),
                       lambda d:d['models'][0]['sites'][0].update(ri=215),
                       lambda d:d['models'][0]['sites'][1]['positions']['CB'].__setitem__(0,90),
                       lambda d:d['models'][0]['sites'][0]['positions']['N'].__setitem__(0,9999),
                       lambda d:d['models'][0]['sites'][-1]['positions'].pop('C')]:
            bad=deepcopy(payload)
            change(bad)
            result.write_bytes(loops.encoded(bad))
            with self.assertRaises(ValueError):link.after(q,row,params,out)
        result.write_bytes(previous)
        link.after(q,link.before(q,row['id'],params),params,out)
        with q.db(True) as c:
            q.setstate(c,row['id'],'Complete','')
        status=dict(self.req,action='status')
        self.assertEqual(link.execute(q,status)['payload'],payload)
        self.assertEqual(link.execute(q,dict(status,revision=5))['state'],'Not submitted')
        self.assertEqual(link.execute(q,dict(status,action='history'))[0]['kind'],'loops')
        plan=Path(params['batch'])
        saved=plan.read_bytes()
        plan.write_text('{}')
        with self.assertRaises(ValueError):link.before(q,row['id'],params)
        with self.assertRaises(ValueError):loops.inputs(loops.TASK,params)
        plan.write_bytes(saved)
        result.write_text('{}')
        with self.assertRaises(ValueError):link.execute(q,status)

    def test_packaged_ssh_worker(self):
        self.assertEqual(q.protocols.menu(q.catalog())[loops.TASK]['resource'],'cpu')
        self.assertIn(loops.TASK,devices.REMOTE)
        row,params,out=self.submit('auto')
        request,files=studio_ssh.payload(dict(kind=loops.TASK,params=params))
        self.assertEqual(request['params'],dict(peptide='input.pdb',batch='batch.json'))
        stage=self.root/'jobs'/'test'
        stage.mkdir(parents=True)
        for name,path in files.items():shutil.copyfile(path,stage/name)
        (stage/'request.json').write_bytes(loops.encoded(request))
        subprocess.run([sys.executable,'-B','worker.py','test'],cwd=stage,check=True,timeout=60)
        status=json.loads((stage/'status.json').read_bytes())
        self.assertEqual(status['state'],'done')
        self.assertEqual(set(status['files']),{'report.txt','loops.csv','design-result.json'})
        with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        for name,(_,_,digest) in status['files'].items():
            blob=studio_ssh.artifact(stage/'out',name).read_bytes()
            self.assertEqual(link.sha(blob),digest)
            self.assertEqual(blob,(out/name).read_bytes())


if __name__=='__main__':unittest.main()

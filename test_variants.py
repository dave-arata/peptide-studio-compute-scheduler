"""Offline geometry, frozen Designer queue and isolated SSH packaging checks."""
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
import studio_pdb
import studio_queue as q
import studio_ssh
import studio_variants as variants
from test_topology import site, gly, pdb, atom_map


def standard_atoms(offset=0):
    return [dict(name=name,element=name[0],x=offset+x,y=1,z=2)
            for name,x in [('N',0),('CA',1.45),('C',2.5),('O',3.6)]]


# Synthetic coordinates test geometry only. Atom pair at exactly 2 A is not
# a clash, one at 1.999 is, and the cutoff of 4 A includes the endpoint.
ROWS=(gly(1)+gly(5,-7,chain='B',res='ALA')+
      [site(9,'CB',-3,chain='B',res='ALA'),
       site(10,'O',-5,chain='X',res='LIG',hetero=True),
       site(11,'O',-1.2,chain='W',res='HOH',hetero=True),
       site(12,'H',-1.1,chain='Z',res='LIG',hetero=True),
       site(13,'CA',-1.01,chain='C',alt='A',occ=.2),
       site(14,'CA',-4,chain='C',alt='B',occ=.8),
       site(15,'CA',-2.999,chain='D'),site(16,'CA',3.001,chain='E')])
PDB=pdb(ROWS)
OPTS=dict(cutoff=4,variants=[
    dict(ri=0,to='ALA',atoms=standard_atoms()+[dict(name='CB',element='C',x=-1,y=1,z=2)]),
    dict(ri=1,to='GLY',atoms=standard_atoms(-7))])


class TestGeometry(unittest.TestCase):
    def test_control_and_independent_substitutions(self):
        data=variants.measure(PDB.encode(),OPTS)
        first,second=data['results']
        self.assertEqual(first['beforeClashes'],0)
        self.assertEqual(first['clashes'],1)
        self.assertEqual(first['contacts'],[
            dict(ri=1,before=None,dist=2,pair=['CB','CB']),
            dict(ri=2,before=None,dist=4,pair=['CB','O']),
            dict(ri=5,before=None,dist=3,pair=['CB','CA']),
            dict(ri=6,before=None,dist=1.999,pair=['CB','CA'])])
        self.assertEqual(second['clashes'],0)
        self.assertEqual(second['contacts'][0],dict(ri=0,before=3,dist=None))
        self.assertTrue(all(c['dist'] is None and 'pair' not in c for c in second['contacts']))
        self.assertEqual(data['excluded'],dict(water=1,hydrogen=1,alternate=1))
        reverse={**OPTS,'variants':OPTS['variants'][::-1]}
        self.assertEqual(variants.measure(PDB.encode(),reverse)['results'],[second,first])

    def test_invalid_batch_and_parent_backbone_change(self):
        for bad in [[],[OPTS['variants'][0]]*2,[OPTS['variants'][0]]*385]:
            with self.assertRaises(ValueError):variants.measure(PDB.encode(),{**OPTS,'variants':bad})
        for bad in [True,1.99,8.001,float('nan')]:
            with self.assertRaises(ValueError):variants.measure(PDB.encode(),{**OPTS,'cutoff':bad})
        for corrupt in [
            lambda v:v.update(ri=2),lambda v:v.update(ri=5),lambda v:v.update(to='PHE'),
            lambda v:v['atoms'][1].update(x=.1),lambda v:v['atoms'][0].update(y=float('inf')),
            lambda v:v['atoms'][-1].update(element='N'),lambda v:v['atoms'][-1].update(name='CA')]:
            opts=deepcopy(OPTS)
            corrupt(opts['variants'][0])
            with self.assertRaises(ValueError):variants.measure(PDB.encode(),opts)

    def test_report_binding(self):
        result=variants.measure(PDB.encode(),OPTS)
        manifest=dict(digest=variants.sha(PDB.encode()),settings=OPTS)
        self.assertEqual(variants.verify(variants.encoded(result),manifest),result)
        for corrupt in [lambda d:d.update(digest='wrong'),lambda d:d.update(settingsHash='stale'),
                        lambda d:d['results'].reverse(),lambda d:d['results'][0].update(clashes=-1),
                        lambda d:d['results'][0]['contacts'][0].update(dist=6),
                        lambda d:d['results'][0]['contacts'][0].update(ri=0)]:
            bad=deepcopy(result)
            corrupt(bad)
            with self.assertRaises(ValueError):variants.verify(variants.encoded(bad),manifest)


class TestQueue(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',self.root/'queue'))
        self.enterContext(patch.object(studio_pdb,'CACHE',self.root/'cache'))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.enterContext(patch.object(q,'wake',side_effect=AssertionError('Unexpected dispatch')))
        self.req=dict(title='Variant controls',revision=2,identity='a'*64,digest=link.sha(PDB.encode()),
                      pdb=PDB,atoms=atom_map(ROWS),action='submit',kind='variants',settings=OPTS)

    def test_held_batch_provenance_readback_and_tampering(self):
        job=link.execute(q,self.req)
        self.assertEqual(job['state'],'Held')
        self.assertEqual(job['id'],link.execute(q,self.req)['id'])
        with q.db() as c:
            row=link.one(c,job['id'])
        self.assertEqual(row['device'],'cpu')
        params=json.loads(row['params'])
        out=q.folder(row)
        out.mkdir(parents=True)
        with redirect_stdout(StringIO()):
            variants.run(variants.TASK,params,out)
        link.after(q,link.before(q,row['id'],params),params,out)
        with q.db(True) as c:
            q.setstate(c,row['id'],'Complete','')
        status=dict(self.req,action='status')
        self.assertEqual(link.execute(q,status)['payload']['results'][0]['clashes'],1)
        self.assertEqual(link.execute(q,dict(status,revision=3))['state'],'Not submitted')
        self.assertEqual(link.execute(q,dict(status,action='history'))[0]['kind'],'variants')
        path=Path(params['batch'])
        original=path.read_bytes()
        path.write_text('{}')
        with self.assertRaises(ValueError):link.before(q,row['id'],params)
        with self.assertRaises(ValueError):variants.inputs(variants.TASK,params)
        path.write_bytes(original)
        (out/'design-result.json').write_bytes(b'{}')
        with self.assertRaises(ValueError):link.execute(q,status)

    def test_packaged_remote_worker_matches_local(self):
        self.assertEqual(q.protocols.menu(q.catalog())[variants.TASK]['resource'],'cpu')
        self.assertIn(variants.TASK,devices.REMOTE)
        job=link.execute(q,dict(self.req,target='auto'))
        with q.db() as c:
            row=link.one(c,job['id'])
        params=json.loads(row['params'])
        request,files=studio_ssh.payload(dict(kind=variants.TASK,params=params))
        self.assertEqual(request['params'],dict(peptide='input.pdb',batch='batch.json'))
        stage=self.root/'jobs'/'test'
        stage.mkdir(parents=True)
        for name,path in files.items():shutil.copyfile(path,stage/name)
        (stage/'request.json').write_bytes(variants.encoded(request))
        subprocess.run([sys.executable,'-B','worker.py','test'],cwd=stage,check=True,timeout=25)
        status=json.loads((stage/'status.json').read_bytes())
        self.assertEqual(status['state'],'done')
        self.assertEqual(set(status['files']),{'report.txt','variants.csv','design-result.json'})
        out=q.folder(row)
        out.mkdir(parents=True)
        with redirect_stdout(StringIO()):variants.run(variants.TASK,params,out)
        for name,(_,_,digest) in status['files'].items():
            raw=studio_ssh.artifact(stage/'out',name).read_bytes()
            self.assertEqual(variants.sha(raw),digest)
            self.assertEqual(raw,(out/name).read_bytes())


if __name__=='__main__':unittest.main()

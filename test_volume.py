import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import venv
import studio_volume as v

class VolumeTest(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)
        self.path=self.root/'test.bin'
        self.data=bytes([0,0,4,7,21,30,88,255])
        self.path.write_bytes(self.data)
        self.p=dict(x=2,y=2,z=2,volume=str(self.path),digest=hashlib.sha256(self.data).hexdigest())

    def test_profile_and_provenance(self):
        v.run(v.KIND,self.p,self.root)
        data=json.loads((self.root/'volume-profile.json').read_bytes())
        a=v.verify(data,self.p)
        self.assertEqual([a[k] for k in ('median','p95','mean','voxels','nonzero')],[14,255,50.625,8,6])
        self.assertEqual(len((self.root/'intensities.csv').read_text().splitlines()),257)
        for field,value in [('voxels',1),('median',0),('dims',[1,1,8]),('digest','changed')]:
            with self.assertRaises(ValueError):v.verify({**data,field:value},self.p)
        with self.assertRaises(ValueError):v.validate(v.KIND,dict(self.p,x=1))
        self.path.write_bytes(b'1'*8)
        with self.assertRaises(ValueError):v.run(v.KIND,self.p,self.root)

    def test_median(self):
        for seq,expected in [([0,255],127.5),([0,22,34],22),([0],0)]:
            self.assertEqual(v.stats([seq.count(i) for i in range(256)])['median'],expected)

    def test_held_cpu_queue(self):
        for f in Path(__file__).resolve().parent.glob('*.py'):
            shutil.copyfile(f,self.root/f.name)
        venv.EnvBuilder(with_pip=False).create(self.root/'.venv')
        (self.root/'.venv/Lib/site-packages/engines.pth').write_text(str(Path(sys.prefix)/'Lib/site-packages')+'\n')
        req=dict(id='fixture',file=str(self.path),digest=self.p['digest'],dims=[2,2,2],submit=True)
        def call(r):
            return json.loads(subprocess.check_output([sys.executable,'-I','-B',str(self.root/'studio_volume.py')],
                   input=json.dumps(r).encode(),cwd=self.root,timeout=30))
        self.assertIsNone(call(dict(req,submit=False)))
        held=call(req)
        self.assertEqual(held['state'],'Held')
        self.assertEqual(call(req)['id'],held['id'])
        subprocess.run([sys.executable,'-B','-c',
            "import studio_queue as q,studio_dispatch as d,sys; from pathlib import Path; assert q.ROOT==Path.cwd(); q.wake=lambda:None; q.change('release',sys.argv[1]);d.dispatch()",held['id']],
            cwd=self.root,check=True,timeout=60)
        done=call(dict(req,submit=False))
        self.assertEqual(done['state'],'Complete',done)
        self.assertEqual(done['result']['median'],14)

    def test_ssh_worker(self):
        import studio_ssh as ssh
        folder=self.root/'jobs'/'example'
        folder.mkdir(parents=True)
        req,files=ssh.payload(dict(kind=v.KIND,params=self.p))
        for name,path in files.items():shutil.copyfile(path,folder/name)
        (folder/'request.json').write_text(json.dumps(req))
        subprocess.run([sys.executable,'-B','worker.py','test'],cwd=folder,check=True,timeout=35)
        status=json.loads((folder/'status.json').read_bytes())
        self.assertEqual(status['state'],'done')
        for name in ('intensities.csv','report.txt','volume-profile.json'):
            data=ssh.artifact(folder/'out',name).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(),status['files'][name][2])

if __name__=='__main__':unittest.main()

"""Offline numeric checks and transport contract for the surface task."""
import contextlib
import io
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import studio_surface as s

OPTIONS=dict(probe=1.4,points=4096)
SPHERE=4*math.pi*3.1**2

def atom(i,x,chain='A',res='ALA',name='CA',elem='C',alt=' ',occ=1):
    return (f'ATOM  {i:5d} {name:>4}{alt}{res:>3} {chain}{i:4d}    '
            f'{x:8.3f}{0:8.3f}{0:8.3f}{occ:6.2f}{0:6.2f}          {elem:>2}\n').encode('ascii')

class TestSurface(unittest.TestCase):
    def test_single_sphere_and_nonintersecting_sites(self):
        self.assertAlmostEqual(s.measure(atom(1,0),OPTIONS)['area_A2'],SPHERE,places=5)
        result=s.measure(atom(1,-10)+atom(2,10,'B'),dict(probe=0,points=96))
        self.assertAlmostEqual(result['area_A2'],8*math.pi*1.7**2,places=5)
        self.assertEqual(result['buried_A2'],0)

    def test_spherical_caps_and_chain_identity(self):
        # At a distance of one radius the hidden cap is 1/4 of each sphere.
        for chain in ['A','B']:
            result=s.measure(atom(1,-1)+atom(2,2.1,chain),OPTIONS)
            self.assertAlmostEqual(result['area_A2'],1.5*SPHERE,delta=0.004*SPHERE)
            self.assertAlmostEqual(result['buried_A2'],0 if chain=='A' else SPHERE/2,delta=0.004*SPHERE)
            self.assertEqual(result,s.measure(atom(1,-1)+atom(2,2.1,chain),OPTIONS))

    def test_nested_radii(self):
        result=s.measure(atom(1,0)+atom(2,.05,'B',name='O',elem='O'),OPTIONS)
        self.assertEqual(result['rows'][1]['area_A2'],0)
        self.assertAlmostEqual(result['area_A2'],SPHERE,places=5)

    def test_first_model_occupancy_filter_and_fallback(self):
        raw=(atom(1,0,alt='A',occ=.25)+atom(1,1,alt='B',occ=.75)+
             atom(2,3,res='HOH')+atom(3,4,elem='D')+atom(4,5,occ=0)+
             atom(5,6,elem='ZN')+b'ENDMDL\n'+atom(6,7))
        result=s.measure(raw,OPTIONS)
        self.assertEqual(result['atoms'],2)
        self.assertEqual(result['rows'][0]['altloc'],'B')
        self.assertEqual(result['rows'][1]['ri'],4)
        self.assertEqual(result['excluded'],dict(water=1,alternate=1,hydrogen=1,unoccupied=1))
        self.assertEqual(result['fallback'],{'ZN':1})

    def test_reject_ambiguous_or_invalid_inputs(self):
        for raw in [b'',atom(1,0)+atom(1,1),atom(1,1)+atom(2,1),atom(1,0,elem='H'),atom(1,float('nan'))]:
            with self.assertRaises(ValueError):s.measure(raw,OPTIONS)
        for field,value in [('probe',-1),('probe',float('nan')),('points',4097),('points',96.5)]:
            with self.assertRaises(ValueError):s.measure(atom(1,1),{**OPTIONS,field:value})

    def test_worker_files_and_integrity(self):
        import studio_devices
        import studio_protocols
        import studio_queue
        import studio_ssh
        self.assertIn(s.TASK,studio_devices.REMOTE)
        self.assertEqual(studio_protocols.menu(studio_queue.catalog())[s.TASK]['resource'],'cpu')
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)
            pdb=out/'original.pdb'
            pdb.write_bytes(atom(1,0)+atom(2,3.1,'B'))
            params=dict(peptide=str(pdb),**OPTIONS)
            request,files=studio_ssh.payload(dict(kind=s.TASK,params=params))
            self.assertEqual(request['params']['peptide'],'input.pdb')
            self.assertEqual(params['peptide'],str(pdb))
            self.assertEqual(set(files),{'input.pdb','studio_surface.py','worker.py'})
            self.assertTrue(all(f.is_file() for f in files.values()))
            with contextlib.redirect_stdout(io.StringIO()):s.run(s.TASK,params,out)
            for name in ['report.txt','surface.csv','design-result.json']:
                self.assertTrue(studio_ssh.artifact(out,name).is_file())
            with self.assertRaises(ValueError):studio_ssh.artifact(out,'../surface.csv')
            result=(out/'design-result.json').read_bytes()
            # Run only the packaged SSH files, without a server or access to any queue.
            stage=out/'jobs'/'sample'
            stage.mkdir(parents=True)
            for name,path in files.items():shutil.copyfile(path,stage/name)
            (stage/'request.json').write_text(json.dumps(request),encoding='utf8')
            subprocess.run([sys.executable,'-B','worker.py','selftest'],cwd=stage,check=True,timeout=30)
            status=json.loads((stage/'status.json').read_bytes())
            self.assertEqual(status['state'],'done')
            self.assertEqual(set(status['files']),{'report.txt','surface.csv','design-result.json'})
            for name,(_,_,digest) in status['files'].items():
                raw=studio_ssh.artifact(stage/'out',name).read_bytes()
                self.assertEqual(hashlib.sha256(raw).hexdigest(),digest)
            self.assertEqual((stage/'out'/'design-result.json').read_bytes(),result)
            d=json.loads(result)
            manifest=dict(digest=d['digest'],settings=OPTIONS)
            self.assertEqual(s.verify(result,manifest),d)
            with self.assertRaises(ValueError):s.verify(result,{**manifest,'digest':'stale'})
            with self.assertRaises(ValueError):s.verify(result,{**manifest,'settings':{**OPTIONS,'probe':1}})
            d['area_A2']+=1
            with self.assertRaises(ValueError):s.verify(json.dumps(d),manifest)

if __name__=='__main__':unittest.main()

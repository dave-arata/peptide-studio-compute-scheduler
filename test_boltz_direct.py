"""Offline direct-complex lifecycle tests, with synthetic structures and a private queue."""
from contextlib import redirect_stdout
from importlib.util import find_spec
from pathlib import Path
from types import ModuleType
from unittest.mock import Mock,patch
import io
import json
import shutil
import subprocess
import sys
import tempfile
import unittest

import studio_boltz as b
import studio_boltz_direct as direct
import studio_boltz_worker as worker
import studio_queue as q
from test_boltz_rank import synthetic
from test_ligand import ETHANOL

DOCK=all(find_spec(k) for k in ('rdkit','gemmi','numpy'))


class Runtime(unittest.TestCase):
    def test_physics_reaches_model_and_plain_stays_plain(self):
        root=Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree,root)
        for arm,on in [('potentials',True),('plain',False)]:
            model=ModuleType('boltz.main')
            package=ModuleType('boltz')
            package.main=model
            model.cli=Mock()
            fake=ModuleType('torch')
            fake.__version__='test'
            with patch.object(worker.subprocess,'run',return_value=subprocess.CompletedProcess([],0)) as cmd,\
                 patch.object(worker,'top',return_value=b'test'):
                worker.predict(sys.executable,worker.__file__,root/'complex.yaml',root/arm,arm,135,2,'cpu',root/'run.log',False)
            argv=cmd.call_args.args[0]
            with patch.object(sys,'argv',argv[2:]),patch.dict(sys.modules,{'torch':fake,'boltz':package,'boltz.main':model}),\
                 patch.object(b.cli.metadata,'version',return_value=b.cli.ENGINE),redirect_stdout(io.StringIO()):
                b.cli.main()
            args=model.cli.main.call_args.kwargs['args']
            self.assertEqual('--use_potentials' in args,on)
            self.assertEqual(args[args.index('--diffusion_samples')+1],'2')
            self.assertEqual(args[args.index('--seed')+1],'135')

    def test_new_scheduler_cli_defaults(self):
        args=['--sequence','AAAA','--smiles','CCO','--hold']
        for flags,expected in [([],b.ON),(['--without-potentials'],b.OFF),(['--paired'],b.PAIR)]:
            with patch.object(q,'submit',side_effect=lambda r:r):
                task=b.command(args+flags)
            self.assertTrue(task['hold'])
            self.assertEqual(task['params']['physics'],expected)
            self.assertEqual(task['params']['study'],b.DIRECT)
            self.assertNotIn('job',task['params'])

    def test_replay_and_setting_transfer(self):
        catalog=q.catalog()
        original=dict(study=b.RANK,seed=702,samples=4,chain='K',job='a'*32,
                      physics=b.OFF,platform=b.CPU,prediction='')
        selection=dict(kind=b.KIND,params=original,name='Saved measurement')
        form=q.protocols.catalog_reply(catalog,selection)
        self.assertEqual(form['saved']['params'],original)
        adapted=q.protocols.catalog_reply(catalog,selection,adapt=True)['saved']['params']
        self.assertEqual(adapted,dict(study=b.RANK,seed=702,samples=4,physics=b.OFF,platform=b.CPU))
        panel=dict(selection,params=dict(original,study=b.PANEL,physics=b.PAIR,seed=149,samples=1))
        self.assertEqual(q.protocols.catalog_reply(catalog,panel)['saved']['params'],panel['params'])
        self.assertEqual(q.protocols.catalog_reply(catalog,panel)['protocol'],panel['name'])
        self.assertNotIn('study',q.protocols.catalog_reply(catalog,panel,adapt=True)['saved']['params'])
        # Legacy Colab packages and installed workers verify the runner's exact hash.
        runner=(b.ROOT/'studio_boltz_cli.py').read_bytes().replace(b'\r\n',b'\n')
        self.assertEqual(b.sha(runner),'e282c60491960f06cf2e6d3819ef86c2bfb60020db471f29f2b65584f5f3e1c9')


@unittest.skipUnless(DOCK,'Run with the docking environment.')
class Direct(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.input=self.root/'ligand.sdf'
        self.input.write_text(ETHANOL)
        self.reference=self.root/'chain.pdb'
        self.ca=[(0.,0.,-3.),(3.7,0.,-3.),(3.7,3.7,-3.),(3.7,3.7,-6.7)]
        self.reference.write_text(''.join(
            f'ATOM  {i:5d}  CA  ALA A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  \n'
            for i,(x,y,z) in enumerate(self.ca,1))+'END\n')
        self.refs=dict(referenceProtein=str(self.reference),referenceLigand=str(self.input))
        self.coords=direct.rank._ligand(ETHANOL).GetConformer().GetPositions()
        self.data=dict(sequence='AAAA',smiles='CCO',chain='K')
        self.out=self.root/'work'
        self.cache=self.root/'cache'
        self.cache.mkdir()
        (self.cache/'mols').mkdir()
        (self.cache/'mols/fixture').touch()
        (self.cache/'boltz2_conf.ckpt').write_bytes(b'Synthetic cache')
        self.model=self.make()
        self.source=self.root/'complex.cif'
        self.source.write_bytes(self.model)
        self.spec=q.catalog()[b.KIND]
        for cm in (patch.object(q,'HOME',self.root/'queue'),patch.dict(q.PY,{'dock':Path(sys.executable)}),
                   patch.dict('os.environ',PEPTIDE_BOLTZ_CPU_PYTHON=sys.executable,
                              PEPTIDE_BOLTZ_GPU_PYTHON=sys.executable,BOLTZ_CACHE=str(self.cache)),
                   patch.object(q,'wake',side_effect=AssertionError('Do not launch a dispatcher')),
                   patch.object(b,'ssh_predict',side_effect=AssertionError('No remote work')),
                   redirect_stdout(io.StringIO())):
            cm.__enter__()
            self.addCleanup(cm.__exit__,None,None,None)

    def make(self,shift=0.):
        return synthetic('AAAA',self.ca,['C1','C2','O1'],'CCO',self.coords+[shift,0,0])

    def test_inputs_and_local_preview(self):
        with patch.object(b,'python_for',return_value=self.root/'missing'):
            blob=b.reports(q,dict(preview={**self.data,'smiles':'OCC'}))
            self.assertEqual((blob['smiles'],blob['charge'],blob['heavyAtoms']),('CCO',0,3))
            self.assertFalse(b.reports(q,{})['preflight']['CPU']['ready'])
            with self.assertRaisesRegex(ValueError,'runtime unavailable'):
                q.validate(self.spec,self.data)
        for values in [dict(ligandFile=str(self.input)),dict(molBlock='\n'+ETHANOL.split('\n',1)[1])]:
            p=q.validate(self.spec,dict(sequence='A A A a',**values))
            self.assertEqual((p['smiles'],p['sequence'],p['molBlock'],p['ligandFile']),('CCO','AAAA','',''))
        for patchdata in [dict(smiles='C.CC'),dict(smiles='CCO\nmetadata'),dict(smiles=''),
                          dict(sequence='AAA'),dict(sequence='AA*D'),dict(molBlock=ETHANOL),
                          dict(referenceLigand=str(self.input)),dict(**self.refs,smiles='CCC')]:
            with self.assertRaises(ValueError):q.validate(self.spec,{**self.data,**patchdata})

    def test_cpu_gpu_physics_and_held_task(self):
        for provider in (b.CPU,b.GPU,b.COLAB):
            self.assertEqual(q.validate(self.spec,dict(self.data,platform=provider))['physics'],b.ON)
        entry=q.submit(dict(kind=b.KIND,params=self.data,target='local',hold=True))
        with q.db() as db:
            one=db.execute('SELECT * FROM jobs').fetchall()
        self.assertEqual(len(one),1)
        self.assertEqual((entry['id'],one[0]['state'],one[0]['kind']),(one[0]['id'],'Held',b.KIND))
        stored=json.loads(one[0]['params'])
        self.assertEqual(stored['physics'],b.ON)
        self.assertFalse(stored['job'])
        with patch.object(b,'predict',return_value=self.model) as model:
            b.run(b.KIND,stored,self.out)
        self.assertEqual(model.call_args.args[4],'potentials')
        self.assertTrue(model.call_args.args[-1])
        result=json.loads((self.out/'boltz.json').read_bytes())
        self.assertEqual(result['expectedWeightsSha256'],b.cli.WEIGHT_SHA)
        self.assertEqual(result['direct']['models']['potentials']['sha256'],b.sha(self.model))
        self.assertNotIn('rankings',result)
        self.assertNotIn('job',result)

    def test_paired_plan_keeps_failed_jobs_and_binds_the_inputs(self):
        original=dict(self.data,**self.refs)
        meta=b.preview(q,original)
        self.assertEqual(meta['scaffoldSha256'],'acyclic')
        digest=meta['evaluation']['inputSha256']
        tag='b'*64+'.01.'+digest
        values=dict(original,planKey=tag,physics=b.PAIR)
        for invalid in [dict(samples=3),dict(physics=b.OFF),dict(planKey=tag[:-2]+'xx'),
                        dict(platform=b.COLAB),dict(referenceProtein='',referenceLigand='')]:
            with self.assertRaises(ValueError):q.validate(self.spec,dict(values,**invalid))
        item=q.submit(dict(kind=b.KIND,params=values,target='local',hold=True))
        with q.db(True) as db:
            db.execute("UPDATE jobs SET state='Failed' WHERE id=?",(item['id'],))
        hits=b.reports(q,dict(plan='b'*64))['jobs']
        self.assertEqual([(r['id'],r['key'],r['state']) for r in hits],[(item['id'],tag,'Failed')])
        self.assertFalse(b.reports(q,dict(plan='c'*64))['jobs'])
        params=q.validate(self.spec,values)
        with patch.object(b,'predict',return_value=self.model) as predict:
            b.run(b.KIND,params,self.out)
            self.assertEqual(predict.call_count,2)
        data=json.loads((self.out/'boltz.json').read_text())
        self.assertEqual(data['planKey'],tag)
        self.assertEqual(set(data['direct']['models']),{'plain','potentials'})
        self.reference.write_text(self.reference.read_text()+'REMARK Changed file')
        with patch.object(b,'predict',side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError,'Planned input'):
                b.run(b.KIND,params,self.out)

    def planned_request(self):
        inputs=dict(self.data,**self.refs)
        tag='b'*64+'.02.'+b.preview(q,inputs)['evaluation']['inputSha256']
        return dict(action='submit',kind=b.KIND,target='local',hold=True,receipt=True,
                    params=dict(inputs,planKey=tag,physics=b.PAIR))

    def test_planned_submission_is_atomic_even_after_failure(self):
        from concurrent.futures import ThreadPoolExecutor
        from threading import Barrier
        request=self.planned_request()
        start=Barrier(3)
        def submit(_):
            start.wait(timeout=15)
            return q.submit(request)
        with ThreadPoolExecutor(max_workers=3) as pool:
            items=list(pool.map(submit,range(3)))
        key=items[0]['id']
        self.assertEqual({item['id'] for item in items},{key})
        self.assertEqual(sum(item['created'] for item in items),1)
        for state in ('Held','Queued','Running','Cancelled','Failed','Complete'):
            with q.db(True) as c:
                q.setstate(c,key,state,'Fixture')
            self.assertEqual(q.submit(request),dict(id=key,state=state,created=False))
        self.assertEqual(len(b.reports(q,dict(plan='b'*64))['jobs']),1)
        with self.assertRaisesRegex(ValueError,'different inputs or settings'):
            q.submit(dict(request,params=dict(request['params'],seed=98)))
        # A different, individually valid input may not replace the same plan slot.
        self.reference.write_text(self.reference.read_text()+'REMARK Another revision')
        with self.assertRaisesRegex(ValueError,'different inputs or settings'):
            q.submit(self.planned_request())

    def test_planned_task_must_be_new_local_and_held(self):
        request=self.planned_request()
        for change in (dict(hold=False),dict(target='auto'),dict(target='worker'),
                       dict(edit='c'*32),dict(fastest=True)):
            with self.assertRaisesRegex(ValueError,'held local tasks'):
                q.submit(dict(request,**change))
        with self.assertRaisesRegex(ValueError,'held local tasks'):
            q.submit(request,campaign={})
        for row in ('00','33'):
            params=request['params']
            with self.assertRaisesRegex(ValueError,'evaluation row'):
                q.submit(dict(request,params=dict(params,planKey=params['planKey'].replace('.02.','.'+row+'.'))))
        self.assertFalse(b.reports(q,dict(plan='b'*64))['jobs'])

    def test_legacy_duplicate_attempts_are_readable_and_never_replaced(self):
        request=self.planned_request()
        first=q.submit(request)['id']
        later='c'*32
        with q.db(True) as c:
            q.setstate(c,first,'Failed','Fixture')
            c.execute("""INSERT INTO jobs SELECT ?,seq+1,kind,title,name,params,device,
                pausable,'Complete',message,pct,created+1,updated+1 FROM jobs WHERE id=?""",(later,first))
        self.assertEqual(q.submit(request),dict(id=first,created=False,state='Failed'))
        history=b.reports(q,dict(plan='b'*64))['jobs']
        self.assertEqual([r['id'] for r in history],[first,later])

    def test_frozen_pair_cannot_be_replaced_and_copies_are_unlinked(self):
        import studio_panel as panel
        import studio_devices as devices
        import studio_pdb
        request=self.planned_request()
        key=q.submit(request)['id']
        row=q.view()['items'][0]
        self.assertTrue(row['planned'])
        with q.db() as c:
            item,_=panel._job(q,c,row,None,[])
        self.assertFalse(item['canEdit'])
        self.assertFalse(item['canMove'])
        with self.assertRaisesRegex(ValueError,'frozen'):
            panel.request(q,'move',dict(id=key,target='auto'))
        with patch.object(devices,'list_devices',return_value=[]),patch.object(studio_pdb,'CACHE',self.root/'pdb'):
            copied=q.request(dict(action='catalog',saved='job:'+key))['saved']
            preset=q.request(dict(action='catalog',saved='job:'+key,adapt=True))['saved']
        self.assertFalse(copied['params'].get('planKey'))
        self.assertFalse(preset['params'].get('planKey'))
        with self.assertRaisesRegex(ValueError,'frozen'):
            q.submit(dict(request,params=copied['params'],edit=key))
        with patch.dict(q.PY,main=Path(sys.executable)),self.assertRaisesRegex(ValueError,'frozen'):
            q.submit(dict(kind='inspect',params=dict(peptide=str(self.reference),chain='',positions='',radius=4),
                          hold=True,edit=key))
        new=q.submit(dict(request,params=copied['params']))
        self.assertTrue(new['created'])
        self.assertNotEqual(new['id'],key)
        self.assertEqual([r['planned'] for r in q.view()['items']],[True,False])
        self.assertEqual([r['id'] for r in b.reports(q,dict(plan='b'*64))['jobs']],[key])

    def saved_pair(self,second):
        import studio_panel
        request=self.planned_request()
        key=q.submit(request)['id']
        folder=q.HOME/'jobs'/key
        with patch.object(b,'predict',side_effect=[self.model,second]):
            b.run(b.KIND,q.validate(self.spec,request['params']),folder)
        b.seal(q,key,folder)
        with q.db(True) as c:
            q.setstate(c,key,'Complete','Fixture')
        def read(**params):
            return studio_panel.request(q,'request',dict(action='evaluation',kind=b.KIND,id=key,**params))
        return key,folder,read

    def test_saved_pair_checks_both_poses_before_returning_measurements(self):
        key,folder,read=self.saved_pair(self.make(.3))
        self.assertEqual(read(),b.reports(q,dict(id=key)))
        self.assertEqual(read(model='complex_plain')['model'].encode(),self.model)
        first=folder/'complex_plain.cif'
        first.write_bytes(self.make(.2))
        with self.assertRaisesRegex(ValueError,'changed'):
            read()
        with self.assertRaisesRegex(ValueError,'changed'):
            read(model='complex_potentials')
        first.write_bytes(self.model)
        (folder/'complex_potentials.cif').unlink()
        with self.assertRaisesRegex(ValueError,'unavailable'):
            read()

    def test_failed_prediction_has_no_pose_file(self):
        key,folder,read=self.saved_pair(RuntimeError('No prediction'))
        self.assertFalse((folder/'complex_potentials.cif').exists())
        data=read()['report']
        self.assertIsNone(data['records']['complex_potentials'])
        self.assertIn('complex_potentials',data['issues'])
        self.assertEqual(read(model='complex_plain')['model'].encode(),self.model)
        with self.assertRaisesRegex(ValueError,'geometry checks'):
            read(model='complex_potentials')

    def test_rejected_prediction_preserves_the_failure_and_hash(self):
        key,folder,read=self.saved_pair(self.model.replace(b'A 1 ALA',b'A 1 THR'))
        data=read()['report']
        self.assertEqual(set(data['direct']['models']),{'plain'})
        self.assertIn('complex_potentials',data['issues'])
        with self.assertRaisesRegex(ValueError,'geometry checks'):
            read(model='complex_potentials')
        (folder/'complex_potentials.cif').write_bytes(self.model)
        with self.assertRaisesRegex(ValueError,'changed'):
            read()

    def test_sealed_pair_rejects_inconsistent_mappings(self):
        key,folder,read=self.saved_pair(self.make(.2))
        path=folder/'boltz.json'
        raw=path.read_bytes()
        for change in (
                lambda r:r.update(planKey='z'*64),
                lambda r:r['records'].pop('complex_plain'),
                lambda r:r['records'].update(complex_plain=None),
                lambda r:r['direct']['models']['plain'].update(tag='complex_potentials'),
                lambda r:r['direct']['models']['plain'].update(sha256='f'*64),
                lambda r:r['direct']['models'].pop('plain'),
                lambda r:r['direct']['models'].update(unregistered={})):
            report=json.loads(raw)
            change(report)
            path.write_text(json.dumps(report),encoding='utf8')
            b.seal(q,key,folder)
            with self.assertRaisesRegex(ValueError,'pose references'):
                read()

    def test_process_resource_scope(self):
        import studio_boltz_profile as profile
        dest=self.root/'complex_plain'
        with patch.object(sys,'argv',['cli',str(self.input),str(dest)]),patch.object(b.cli,'main'):
            profile.main()
        data=json.loads(dest.with_suffix('.profile.json').read_bytes())
        self.assertTrue(data['completed'])
        self.assertGreater(data['peakRSSBytes'],0)
        self.assertGreaterEqual(data['seconds'],0)
        with patch.object(sys,'argv',['cli',str(self.input),str(dest)]),patch.object(b.cli,'main',side_effect=RuntimeError('failed')):
            with self.assertRaisesRegex(RuntimeError,'failed'):
                profile.main()
        self.assertFalse(json.loads(dest.with_suffix('.profile.json').read_bytes())['completed'])

    def test_murcko_framework_matches_substituted_ring(self):
        hashes=[b.preview(q,dict(self.data,smiles=s))['scaffoldSha256'] for s in
                ['Cc1ccccc1','Fc1ccccc1','CCCC','C1CCCCC1']]
        self.assertEqual(hashes[0],hashes[1])
        self.assertEqual(len(set(hashes)),3)
        self.assertEqual(hashes[2],'acyclic')
        self.assertEqual(len(hashes[0]),64)

    def test_reference_alignment_single_cutoff_and_replay(self):
        p=q.validate(self.spec,dict(self.data,**self.refs))
        with patch.object(b,'predict',return_value=self.make(2.18)):
            b.run(b.KIND,p,self.out)
        result=json.loads((self.out/'boltz.json').read_bytes())
        model=result['direct']['models']['potentials']
        ref=model['reference']
        self.assertFalse(ref['recovered'])
        self.assertAlmostEqual(ref['rmsd'],2.18,4)
        self.assertAlmostEqual(ref['fit'],0.,6)
        self.assertAlmostEqual(sum(x['percent'] for x in ref['atomErrors']),100.)
        self.assertEqual(ref['cutoff'],2.)
        self.assertGreater(ref['contacts'],0)
        raw=(self.out/'complex.yaml').read_text()
        self.assertNotIn('K',raw)
        self.assertNotIn(str(self.root),raw)
        self.assertNotIn('reference',raw)
        self.assertIn('msa: empty',raw)
        self.assertEqual(result['inputs']['complex'],b.sha(raw.encode()))
        self.assertTrue(result['referenceInputs']['proteinSha256'])

    def test_import_identity_and_seal(self):
        p=q.validate(self.spec,dict(self.data,platform=b.CIF,prediction=str(self.source)))
        key='c'*32
        folder=q.HOME/'jobs'/key
        with patch.object(b,'predict',side_effect=AssertionError):
            b.run(b.KIND,p,folder)
        with q.db(True) as db:
            db.execute("INSERT INTO jobs (id,kind,params,state) VALUES(?,?,?,?)",
                       (key,b.KIND,json.dumps(p),'Complete'))
        b.seal(q,key,folder)
        report=b.reports(q,dict(id=key))['report']
        self.assertIsNone(report['physics'])
        self.assertIsNone(report['seed'])
        one=report['direct']['models']['imported']
        self.assertIsNone(one['reference'])
        raw=b.reports(q,dict(id=key,model=one['tag']))
        self.assertEqual(raw['model'].encode(),self.model)
        (folder/'complex_imported.cif').write_bytes(b'invalid')
        with self.assertRaises(ValueError):b.reports(q,dict(id=key,model=one['tag']))

    def test_local_export_no_upload_and_single_arm(self):
        p=q.validate(self.spec,dict(self.data,platform=b.COLAB,**self.refs))
        with patch.object(b,'predict',side_effect=AssertionError):
            b.run(b.KIND,p,self.out)
        report=json.loads((self.out/'boltz.json').read_bytes())
        self.assertEqual(report['arms'],['potentials'])
        self.assertNotIn('referenceInputs',report)
        self.assertTrue((self.out/'boltz.ipynb').is_file())

    def test_invalid_pair_retained_without_offering_rejected_model(self):
        p=q.validate(self.spec,dict(self.data,physics=b.PAIR))
        with patch.object(b,'predict',side_effect=[self.model,self.model.replace(b'A 1 ALA',b'A 1 THR')]):
            b.run(b.KIND,p,self.out)
        result=json.loads((self.out/'boltz.json').read_bytes())
        self.assertEqual(set(result['direct']['models']),{'plain'})
        self.assertIn('complex_potentials',result['issues'])
        self.assertEqual(set(result['records']),{'complex_potentials','complex_plain'})


if __name__=='__main__':
    unittest.main()

"""Boltz task lifecycle using a disposable local queue and synthetic model bytes.

No remote session, upload, model download or scientific measurement is performed.
The separate panel and ligand tests exercise coordinate evaluation.
"""
import base64
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import studio_boltz as job
import studio_boltz_colab as bridge
import studio_boltz_rank as rank
import studio_queue as q


def synthetic(tag):
    return ('data_mock_'+tag+'\n_atom_site.id 1\n').encode()


class BoltzTask(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.key = 'a'*32
        self.job = 'b'*32
        self.home = self.root/'queue'
        self.out = self.home/'jobs'/self.key
        self.remote = self.root/'linux.json'
        for item in [patch.object(q, 'HOME', self.home),
                     patch.object(q, 'PY', {**q.PY, 'dock':Path(sys.executable)}),
                     patch.object(job, 'BASE', self.root/'runtime'),
                     patch.object(job, 'REMOTE', self.remote),
                     patch.dict('os.environ', PEPTIDE_BOLTZ_CPU_PYTHON=sys.executable,
                                PEPTIDE_BOLTZ_GPU_PYTHON=str(self.root/'missing')),
                     redirect_stdout(io.StringIO())]:
            item.__enter__()
            self.addCleanup(item.__exit__,None,None,None)
        self.spec = dict(job.specs()[0], module=job.__name__)

    def options(self, platform, study=None, **kw):
        p = dict(platform=platform, study=study or job.PANEL)
        if study==job.RANK:
            p.update(job=self.job,chain='A')
        return q.validate(self.spec, {**p, **kw})

    def record(self, p):
        with q.db(True) as db:
            db.execute('INSERT INTO jobs (id,kind,name,params,state,pct,message) VALUES(?,?,?,?,?,?,?)',
                       (self.key,job.KIND,'Offline test',json.dumps(p),'Complete',100,'Test fixture'))
        with self.assertRaises(ValueError):
            self.report()
        job.seal(q, self.key, self.out)
        self.assertEqual(job.reports(q,{})['jobs'][0]['id'], self.key)
        return self.report()['report']

    def report(self, **kw):
        return job.reports(q,dict(id=self.key, **kw))

    def test_catalog_restricts_budget_and_runtime(self):
        p = self.options(job.CPU)
        self.assertEqual((p['seed'],p['samples'],p['physics']),(149,1,job.PAIR))
        self.assertEqual(self.spec['env'],'dock')
        for variant in [dict(seed=150), dict(samples=2), dict(physics=job.ON), dict(platform='unknown'),
                        dict(seed=149.0), dict(samples=True), dict(samples=1.0), dict(seed='149')]:
            with self.assertRaises(ValueError):
                job.validate(job.KIND,{**p,**variant})
        for provider in [job.GPU,job.SSH,job.SSH_GPU]:
            with self.assertRaises(ValueError):
                self.options(provider)
        cif = self.root/'selected.cif'
        cif.write_bytes(synthetic('cif'))
        for provider in [job.CIF,job.CHAI,job.IMPORT]:
            with self.assertRaises(ValueError):
                self.options(provider,prediction=str(cif))
        for values in [dict(job='unknown'),dict(chain='A B'),dict(samples=6),dict(seed=0)]:
            with self.assertRaises(ValueError):
                self.options(job.CPU,job.RANK,**values)

    def test_cpu_paired_failure_seal_and_tampering(self):
        p = self.options(job.CPU)
        calls = []
        missing = job.panel.CASES[-1],'potentials'

        def infer(exe,cli,source,dest,arm,seed,samples,backend,log,offline):
            code = source.stem
            self.assertEqual((seed,samples,backend),(149,1,'cpu'))
            self.assertEqual(source.read_bytes(),job.panel.input_bytes(code))
            calls.append((code,arm))
            if (code,arm)==missing:
                raise RuntimeError('isolated failure')
            return synthetic(dest.name)

        def evaluate(ledger):
            self.assertEqual(set(ledger),set(calls))
            self.assertIsNone(ledger[missing])
            locked = json.loads((self.out/'locked.json').read_bytes())
            self.assertEqual(len(calls),10)
            self.assertEqual(len(locked['records']),10)
            self.assertNotIn('validation',locked)
            for (code,arm),raw in ledger.items():
                tag = code+'_'+arm
                self.assertEqual(locked['records'][tag],job.sha(raw) if raw else None)
            return {'checked':len(ledger)}

        with patch.object(job,'predict',side_effect=infer), patch.object(job.panel,'evaluate',side_effect=evaluate):
            job.run(job.KIND,p,self.out)
        self.assertEqual(calls,[(c,a) for c in job.panel.CASES for a in job.panel.ARMS])
        report = self.record(p)
        self.assertEqual(report['validation']['checked'],10)
        self.assertIn('isolated failure',report['issues']['_'.join(missing)])
        tag = '_'.join(calls[0])
        self.assertEqual(self.report(model=tag)['model'].encode(),synthetic(tag))
        with self.assertRaises(ValueError):
            self.report(model='../outside')
        with self.assertRaises(ValueError):
            self.report(model='_'.join(missing))
        (self.out/(tag+'.cif')).unlink()
        with self.assertRaises(ValueError):
            self.report(model=tag)
        (self.out/(tag+'.cif')).write_bytes(b'changed')
        with self.assertRaises(ValueError):
            self.report(model=tag)
        f = self.out/'boltz.json'
        f.write_bytes(f.read_bytes()+b' ')
        with self.assertRaises(ValueError):
            self.report()

    def test_unavailable_runtime_and_incomplete_ledger(self):
        p = self.options(job.CPU)
        with patch.object(job,'predict',side_effect=RuntimeError('No runtime')), \
             patch.object(job.panel,'evaluate',side_effect=AssertionError):
            with self.assertRaisesRegex(RuntimeError,'No runtime'):
                job.run(job.KIND,p,self.out)
            self.assertFalse((self.out/'boltz.json').exists())
            with self.assertRaises(ValueError):
                job.analyze(q,p,{'code':b'input'},job.panel.ARMS,{},self.out,{})

    def test_ssh_envelope_and_pinned_backend(self):
        key = self.root/'client key'
        known = self.root/'known hosts'
        key.touch()
        known.touch()
        cfg = dict(host='example@host.invalid',port=122,key=str(key),knownHosts=str(known))
        self.remote.write_text(json.dumps(cfg),encoding='utf8')
        p = self.options(job.SSH_GPU)
        raw = job.panel.input_bytes(job.panel.CASES[0])
        response = synthetic('ssh')
        with patch.object(job.shutil,'which',return_value='ssh'), \
             patch.object(job.subprocess,'run',return_value=subprocess.CompletedProcess([],0,response,b'')) as call:
            self.assertEqual(job.ssh_predict(raw,'potentials',p),response)
            args = call.call_args.args[0]
            self.assertIn('StrictHostKeyChecking=yes',args)
            self.assertIn('BatchMode=yes',args)
            self.assertIn('122',args)
            packet = json.loads(call.call_args.kwargs['input'])
            self.assertEqual(base64.b64decode(packet['input']),raw)
            self.assertEqual((packet['backend'],packet['arm']),('gpu','potentials'))
            self.assertEqual(packet['cli'],job.sha(bridge.CLI.read_bytes().replace(b'\r\n', b'\n')))
            self.remote.write_text(json.dumps({**cfg,'port':0}),encoding='utf8')
            with self.assertRaises(ValueError):
                job.ssh_predict(raw,'plain',p)
            self.assertEqual(call.call_count,1)

    def test_live_progress_rejects_mismatched_panel_and_false_completion(self):
        with patch.object(job.subprocess,'run',side_effect=AssertionError), self.assertRaises(ValueError):
            job.reports(q,{'live':True})
        started = dict(state='Running',total=10,finished=1,panel=job.panel.PANEL,
                       records={job.panel.CASES[0]+'_plain':{'sha256':'d'*64}})
        with patch.object(job,'study_enabled',return_value=True), \
             patch.object(job,'ssh_args',return_value=['mock']), patch.object(job.subprocess,'run') as call:
            call.return_value = subprocess.CompletedProcess([],0,job.encode(started),b'')
            self.assertEqual(job.reports(q,{'live':True})['progress'],started)
            for variant in [dict(panel='0'*64),dict(state='Complete'),dict(finished=5),
                            dict(total=9),dict(records={'unknown':{}})]:
                call.return_value = subprocess.CompletedProcess([],0,job.encode({**started,**variant}),b'')
                with self.assertRaises(ValueError):
                    job.reports(q,{'live':True})

    def test_live_models_require_sealed_panel_and_intact_coordinates(self):
        data=synthetic('9EHA')
        records={case+'_'+arm:None for case in job.panel.CASES for arm in job.panel.ARMS}
        records['9EHA_plain']=job.sha(data)
        final=dict(state='Complete',total=10,finished=10,panel=job.panel.PANEL,
                   validation=dict(panel=job.panel.PANEL),records=records)
        response=lambda b:subprocess.CompletedProcess([],0,b,b'')
        req=dict(live=True,model='9EHA_plain')
        with patch.object(job,'study_enabled',return_value=True), patch.object(job,'ssh_args',return_value=['mock']), patch.object(job.subprocess,'run') as call:
            call.side_effect=[response(job.encode(final)),response(data)]
            self.assertEqual(job.reports(q,req)['model'],data.decode())
            self.assertIn('9EHA_model_0.cif',call.call_args.args[0][-1])
            for state,tag in [('Running','9EHA_plain'),('Complete','9EHA_potentials'),('Complete','../../invalid')]:
                call.side_effect=[response(job.encode(dict(final,state=state)))]
                with self.assertRaises(ValueError):
                    job.reports(q,dict(req,model=tag))
            call.side_effect=[response(job.encode(final)),response(data+b'changed')]
            with self.assertRaises(ValueError): job.reports(q,req)

    def test_export_is_offline(self):
        p = self.options(job.COLAB)
        with patch.object(job,'predict',side_effect=AssertionError), \
             patch.object(job,'ssh_predict',side_effect=AssertionError), \
             patch.object(job.panel,'_references',side_effect=AssertionError):
            job.run(job.KIND,p,self.out)
        raw = (self.out/'boltz.ipynb').read_bytes()
        report = self.record(p)
        self.assertEqual(report['notebook'],job.sha(raw))
        self.assertNotIn('validation',report)
        self.assertFalse((self.out/'locked.json').exists())
        self.assertEqual(json.loads(raw)['metadata']['accelerator'],'GPU')
        with self.assertRaises(ValueError):
            self.report(model='unknown')
        (self.out/'boltz.ipynb').write_bytes(raw+b' ')
        with self.assertRaises(ValueError):
            self.report()
        (self.out/'boltz.ipynb').unlink()
        with self.assertRaises(ValueError):
            self.report()

    def test_colab_zip_bound_to_frozen_inputs_and_arm(self):
        archive = self.root/'boltz-results.zip'
        inputs = {k:job.panel.input_bytes(k) for k in job.panel.CASES}
        request,_ = bridge._bundle(inputs,job.panel.ARMS,149,1)

        def make(seed):
            records = {}
            with zipfile.ZipFile(archive,'w') as z:
                for code in inputs:
                    for arm in job.panel.ARMS:
                        key = f'{code}/{arm}/model_0.cif'
                        raw = synthetic(code+'_'+arm)
                        z.writestr(key,raw)
                        records[key] = dict(sha256=job.sha(raw),scores=[.85])
                z.writestr('manifest.json',bridge._encoded(dict(request={**request,'seed':seed},results=records)))

        make(151)
        p = self.options(job.IMPORT,prediction=str(archive))
        with patch.object(job.panel,'evaluate',return_value={'test':True}) as evaluator:
            with self.assertRaises(ValueError):
                job.run(job.KIND,p,self.out)
            evaluator.assert_not_called()
            make(149)
            job.run(job.KIND,p,self.out)
            self.assertEqual(len(evaluator.call_args.args[0]),10)
        report = self.record(p)
        self.assertEqual(report['platform'],job.IMPORT)
        self.assertEqual(len(report['records']),10)
        first = job.panel.CASES[0]+'_plain'
        self.assertEqual(self.report(model=first)['model'].encode(),synthetic(first))

    def test_import_ranking_binds_model_and_original_dock(self):
        selected = self.root/'model.cif'
        raw = synthetic('one')
        selected.write_bytes(raw)
        p = self.options(job.CHAI,job.RANK,prediction=str(selected))
        source = 'version: 1\n'
        data = dict(yamlSha256=job.sha(source.encode()),predictionSha256=job.sha(raw),poses=[{'rank':2}])
        with patch.object(rank,'prepare',return_value=dict(yaml=source)), \
             patch.object(rank,'rank',return_value=data) as ranker:
            job.run(job.KIND,p,self.out)
            ranker.assert_called_once_with(q,self.job,raw,'A','Chai-1')
            report = self.record(p)
            self.assertEqual(report['job'],self.job)
            self.assertEqual(report['arms'],['imported'])
            self.assertEqual(report['rankings']['imported'],data)
            for field in ['yamlSha256','predictionSha256']:
                ranker.return_value = {**data,field:'0'*64}
                with self.assertRaises(ValueError):
                    job.run(job.KIND,p,self.root/field)
                self.assertFalse((self.root/field/'boltz.json').exists())


if __name__=='__main__':
    unittest.main()

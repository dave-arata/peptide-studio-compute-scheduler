"""Designer loop handoff, offline CPU worker and packaged SSH worker parity."""
from contextlib import redirect_stdout
from copy import deepcopy
import csv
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
import studio_loop_model as engine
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
        self._packaged_ssh_worker()

    def test_multi_packaged_ssh_worker(self):
        self.opts.update(method=loops.MULTI,repeats=3)
        self._packaged_ssh_worker()

    def test_ranked_packaged_ssh_worker(self):
        self.opts.update(method=loops.MULTI,repeats=3,ranking=loops.CONSENSUS)
        self._packaged_ssh_worker()

    def test_long_loop_packaged_ssh_worker(self):
        self.opts.update(method=loops.LONG,repeats=3,ranking=loops.CONSENSUS)
        self._packaged_ssh_worker()

    def _package(self):
        self.assertEqual(q.protocols.menu(q.catalog())[loops.TASK]['resource'],'cpu')
        self.assertIn(loops.TASK,devices.REMOTE)
        row,params,out=self.submit('auto')
        request,files=studio_ssh.payload(dict(kind=loops.TASK,params=params))
        self.assertEqual(request['params'],dict(peptide='input.pdb',batch='batch.json'))
        self.assertEqual('studio_loop_rank.py' in files,'ranking' in self.opts)
        stage=self.root/'jobs'/'test'
        stage.mkdir(parents=True)
        for name,path in files.items():shutil.copyfile(path,stage/name)
        (stage/'request.json').write_bytes(loops.encoded(request))
        return stage,params,out

    def _packaged_ssh_worker(self):
        stage,params,out=self._package()
        subprocess.run([sys.executable,'-B','worker.py','test'],cwd=stage,check=True,timeout=60)
        status=json.loads((stage/'status.json').read_bytes())
        self.assertEqual(status['state'],'done')
        self.assertEqual(set(status['files']),{'report.txt','loops.csv','design-result.json'})
        with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        for name,(_,_,digest) in status['files'].items():
            blob=studio_ssh.artifact(stage/'out',name).read_bytes()
            self.assertEqual(link.sha(blob),digest)
            self.assertEqual(blob,(out/name).read_bytes())

    def test_multi_ssh_failure_reports_published(self):
        self.opts.update(method=loops.MULTI,repeats=3)
        stage,_,_=self._package()
        (stage/'studio_loop_model.py').write_text(
            f'MULTI_METHOD={loops.MULTI!r}\ndef predict(*args): raise ValueError("No closure.")\n')
        worker=subprocess.run([sys.executable,'-B','worker.py','test'],cwd=stage,timeout=60)
        self.assertNotEqual(worker.returncode,0)
        status=json.loads((stage/'status.json').read_bytes())
        self.assertEqual(status['state'],'failed')
        self.assertIn('All 3 loop searches failed',status['error'])
        self.assertEqual(set(status['files']),{'report.txt','loops.csv'})
        self.assertEqual((stage/'out'/'loops.csv').read_text().count(',Failed,'),3)

    def test_multi_bounds_and_legacy(self):
        plan=dict(self.opts,method=loops.MULTI,repeats=3)
        link.validate(dict(self.req,settings=plan))
        ranked=dict(plan,ranking=loops.CONSENSUS)
        for count in (3,5):
            link.validate(dict(self.req,settings=dict(ranked,repeats=count)))
        for opts in [dict(self.opts,method=loops.MULTI),dict(self.opts,repeats=1),
                     dict(self.opts,ranking=loops.CONSENSUS),dict(ranked,repeats=1),
                     dict(plan,ranking=True),dict(plan,ranking='unknown'),dict(plan,ranking=None),
                     dict(plan,method=loops.METHOD),dict(plan,repeats=True),dict(plan,repeats=2),
                     dict(plan,repeats=3.0),dict(plan,repeats=5,attempts=820),
                     dict(plan,attempts=1366),dict(plan,extra=0)]:
            with self.assertRaises(ValueError):
                link.validate(dict(self.req,settings=opts))
        for count,starts in [(1,4096),(3,1365),(5,819)]:
            link.validate(dict(self.req,settings=dict(plan,repeats=count,attempts=starts)))
        # Identical legacy settings never acquire new protocol fields.
        legacy=link.execute(q,self.req)
        current=link.execute(q,dict(self.req,settings=dict(plan,repeats=1)))
        self.assertNotEqual(legacy['id'],current['id'])
        self.assertEqual(set(legacy['settings']),{'seed','attempts','keep','sites'})

    def test_multi_actual_queue_and_verified_readback(self):
        self.opts.update(method=loops.MULTI,repeats=3)
        row,params,out=self.submit()
        log=StringIO()
        with redirect_stdout(log):loops.run(loops.TASK,params,out)
        progress=[int(s.split()[1]) for s in log.getvalue().splitlines() if s.startswith('PROGRESS ')]
        self.assertEqual(progress,sorted(progress))
        self.assertEqual(progress[-1],100)
        result=out/'design-result.json'
        data=json.loads(result.read_bytes())
        self.assertEqual([r['seed'] for r in data['runs']],[13,14,15])
        self.assertEqual(data['models'],data['runs'][0]['models'])
        self.assertTrue(all(not r['error'] and r['models'] for r in data['runs']))
        self.assertIn('Pairwise rank-1 CA RMSD',(out/'report.txt').read_text())
        self.assertIn('Rank-1 CA seed spread (RMS over all pairs)',(out/'report.txt').read_text())
        with (out/'loops.csv').open(encoding='utf8') as f:
            records=list(csv.DictReader(f))
        self.assertEqual({r['seed'] for r in records},{'13','14','15'})
        self.assertEqual(len(records),sum(len(r['models']) for r in data['runs']))
        for damage in [lambda d:d['runs'].pop(),
                       lambda d:d['runs'].reverse(),
                       lambda d:d['runs'][0].update(error='Unexpected status'),
                       lambda d:d['runs'][1].update(models=[]),
                       lambda d:d['runs'][2].update(seed=0),
                       lambda d:d['runs'][1]['models'][0]['sites'][0]['positions']['C'].__setitem__(0,-10),
                       lambda d:d['runs'][2]['models'][0].update(closure=1),
                       lambda d:d['models'][0].update(clashes=99),
                       lambda d:d.update(method=loops.METHOD),
                       lambda d:d['settings'].update(repeats=5)]:
            bad=deepcopy(data)
            damage(bad)
            result.write_bytes(loops.encoded(bad))
            with self.assertRaises(ValueError):
                link.after(q,row,params,out)
        result.write_bytes(loops.encoded(data))
        link.after(q,link.before(q,row['id'],params),params,out)
        with q.db(True) as c:
            q.setstate(c,row['id'],'Complete','')
        job=link.execute(q,dict(self.req,action='status'))
        self.assertEqual(job['payload'],data)
        self.assertEqual(job['settings'],self.opts)
        self.assertEqual(link.execute(q,dict(self.req,action='history'))[0]['settings'],self.opts)

    def test_failed_seed_wraparound_and_retries(self):
        self.opts.update(method=loops.MULTI,repeats=5,seed=2**31-1)
        row,params,out=self.submit()
        models=engine.predict(self.raw,dict(self.opts,seed=13))
        error=ValueError('No closure.\nTry a larger budget.')
        with patch.object(engine,'predict',side_effect=[error,models,models,error,models]) as predict:
            with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        data=json.loads((out/'design-result.json').read_bytes())
        self.assertEqual([call.args[1]['seed'] for call in predict.call_args_list],[2**31-1,0,1,2,3])
        self.assertEqual([r['seed'] for r in data['runs']],[2**31-1,0,1,2,3])
        self.assertEqual(data['runs'][0]['error'],'No closure. Try a larger budget.')
        self.assertEqual(data['runs'][0]['models'],[])
        self.assertEqual(data['models'],data['runs'][1]['models'])
        self.assertIn('3 of 5 seeds',(out/'report.txt').read_text())
        self.assertEqual((out/'loops.csv').read_text().count(',Failed,'),2)
        link.after(q,row,params,out)

    def test_no_successful_run_cannot_complete(self):
        self.opts.update(method=loops.MULTI,repeats=3)
        row,params,out=self.submit()
        with patch.object(engine,'predict',side_effect=ValueError('No closure')) as predict:
            with redirect_stdout(StringIO()),self.assertRaisesRegex(ValueError,'All 3 loop searches failed'):
                loops.run(loops.TASK,params,out)
        self.assertEqual(predict.call_count,3)
        self.assertIn('0 of 3 seeds',(out/'report.txt').read_text())
        self.assertEqual((out/'loops.csv').read_text().count(',Failed,'),3)
        self.assertFalse((out/'design-result.json').exists())

    def test_worker_consensus_keeps_the_exact_unranked_guided_pool(self):
        import studio_loop_rank
        self.opts.update(method=loops.MULTI,repeats=3)
        original,inputs,folder=self.submit()
        with redirect_stdout(StringIO()):loops.run(loops.TASK,inputs,folder)
        baseline=json.loads((folder/'design-result.json').read_bytes())
        self.assertNotIn('ranking',baseline)
        self.assertNotIn('consensus_rank',(folder/'loops.csv').read_text())
        self.opts.update(ranking=loops.CONSENSUS)
        row,params,out=self.submit()
        self.assertNotEqual(original['id'],row['id'])
        with patch.object(studio_loop_rank,'rank',wraps=studio_loop_rank.rank) as ranker:
            log=StringIO()
            with redirect_stdout(log):loops.run(loops.TASK,params,out)
            progress=[int(s.split()[1]) for s in log.getvalue().splitlines() if s.startswith('PROGRESS ')]
            self.assertEqual(progress,sorted(progress))
            self.assertEqual(progress[-1],100)
            self.assertIn('Ranking retained models',log.getvalue())
            result=out/'design-result.json'
            data=json.loads(result.read_bytes())
            self.assertEqual(data['models'],baseline['models'])
            self.assertEqual(data['runs'],baseline['runs'])
            # Exercise the complete read path. Only the worker may run the ranker.
            link.after(q,link.before(q,row['id'],params),params,out)
            with q.db(True) as c:
                q.setstate(c,row['id'],'Complete','')
            self.assertEqual(link.execute(q,dict(self.req,action='status'))['payload'],data)
            self.assertEqual(ranker.call_count,1)
        contenders={(r['seed'],i) for r in data['runs'] for i in range(1,len(r['models'])+1)}
        self.assertEqual({(r['seed'],r['rank']) for r in data['ranking']},contenders)
        with (out/'loops.csv').open(encoding='utf8') as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),len(contenders))
        self.assertIn('Consensus first choice',(out/'report.txt').read_text())
        for i,record in enumerate(sorted(rows,key=lambda r:int(r['consensus_rank'])),1):
            entry=data['ranking'][i-1]
            self.assertEqual(int(record['consensus_rank']),i)
            self.assertEqual(int(record['seed']),entry['seed'])
            self.assertEqual(int(record['rank']),entry['rank'])
            self.assertEqual(float(record['consensus_score']),entry['score'])
            self.assertEqual(int(record['other_seeds_within_2A']),entry['support'])
            self.assertEqual(int(record['other_successful_seeds']),2)
            self.assertEqual(float(record['nearest_per_seed_CA_RMS_A']),entry['distance'])
        for damage in [lambda d:d.pop('ranking'),lambda d:d.update(ranking='bad'),
                       lambda d:d['ranking'].pop(),lambda d:d['ranking'].reverse(),
                       lambda d:d['ranking'].__setitem__(1,d['ranking'][0]),
                       lambda d:d['ranking'][0].update(extra='bad'),
                       lambda d:d['ranking'][0].update(seed=-1),
                       lambda d:d['ranking'][0].update(rank=0),
                       lambda d:d['ranking'][0].update(rank=True),
                       lambda d:d['ranking'][0].update(support=False),
                       lambda d:d['ranking'][0].update(score=-0.1),
                       lambda d:d['ranking'][0].update(score='0'),
                       lambda d:d['ranking'][0].update(score=float('nan')),
                       lambda d:d['ranking'][0].update(distance=float('inf')),
                       lambda d:d['ranking'][0].update(distance=d['ranking'][0]['distance']+.01),
                       lambda d:d['ranking'][0].update(support=(d['ranking'][0]['support']+1)%3)]:
            bad=deepcopy(data)
            damage(bad)
            with self.assertRaises(ValueError):loops.verify(json.dumps(bad).encode(),self.req,self.raw)

    def test_consensus_needs_two_successful_seeds(self):
        self.opts.update(method=loops.MULTI,repeats=3,ranking=loops.CONSENSUS)
        row,params,out=self.submit()
        models=engine.predict(self.raw,self.opts)
        error=ValueError('No closure.')
        with patch.object(engine,'predict',side_effect=[error,models,error]):
            with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        data=loops.verify((out/'design-result.json').read_bytes(),self.req,self.raw)
        self.assertEqual(data['ranking'],[])
        self.assertEqual(data['models'],models)
        self.assertIn('Consensus unavailable',(out/'report.txt').read_text())
        with (out/'loops.csv').open(encoding='utf8') as f:
            records=list(csv.DictReader(f))
        self.assertEqual(len(records),len(models)+2)
        self.assertTrue(all(not r['consensus_rank'] and None not in r for r in records))
        with patch.object(engine,'predict',side_effect=error):
            failed=self.root/'failed'
            failed.mkdir()
            with redirect_stdout(StringIO()),self.assertRaisesRegex(ValueError,'All 3 loop searches failed'):
                loops.run(loops.TASK,params,failed)
            self.assertIn('Consensus unavailable',(failed/'report.txt').read_text())
            self.assertFalse((failed/'design-result.json').exists())

    def test_consensus_excludes_unsuccessful_seeds_and_keeps_seed_wrap(self):
        self.opts.update(method=loops.MULTI,repeats=5,ranking=loops.CONSENSUS,seed=2**31-1)
        row,params,out=self.submit()
        models=engine.predict(self.raw,dict(self.opts,seed=13))
        error=ValueError('No closure.')
        with patch.object(engine,'predict',side_effect=[models,error,error,models,error]):
            with redirect_stdout(StringIO()):loops.run(loops.TASK,params,out)
        data=loops.verify((out/'design-result.json').read_bytes(),self.req,self.raw)
        self.assertEqual({r['seed'] for r in data['ranking']},{2,2**31-1})
        self.assertEqual(len(data['ranking']),2*len(models))
        self.assertTrue(all(r['support']==1 and r['distance']<1e-8 for r in data['ranking']))
        self.assertEqual(data['ranking'][0]['seed'],2)
        with (out/'loops.csv').open(encoding='utf8') as f:
            records=list(csv.DictReader(f))
        self.assertTrue(all(None not in r and (bool(r['consensus_rank'])==(r['run_status']=='Complete'))
                            for r in records))

    def test_mismatched_engine_never_claims_a_new_method(self):
        self.opts.update(method=loops.MULTI,repeats=1)
        row,params,out=self.submit()
        with patch.object(engine,'MULTI_METHOD',None,create=True):
            with redirect_stdout(StringIO()),self.assertRaisesRegex(ValueError,'matching loop prediction worker'):
                loops.run(loops.TASK,params,out)


if __name__=='__main__':unittest.main()

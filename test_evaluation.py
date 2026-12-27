"""Offline validation-task checks. Pass --timed for two real installation checks.

All databases and workers live in disposable folders. The SSH package is
executed on the test computer, without creating a network connection.
"""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import venv

if __name__ == '__main__' and sys.argv[1:] == ['--isolated']:
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import studio_cpu_study as study
import studio_devices as devices
import studio_evaluation as evaluation
import studio_panel as panel
import studio_queue as q
import studio_ssh as ssh

SOURCE = Path(__file__).resolve().parent
TIMED = __name__ == '__main__' and '--timed' in sys.argv


def report_request(**params):
    return panel.request(q, 'request', dict(action='evaluation', **params))


def held():
    return panel.request(q, 'request', dict(
        action='submit', name='Temporary CPU validation', kind=evaluation.TIMED,
        params={'mode': evaluation.SMOKE}, hold=True, target='local'))['id']


class Evaluation(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q, 'HOME', self.root/'runs'))
        self.enterContext(patch.dict(q.PY, main=Path(sys.executable)))
        self.enterContext(patch.object(q, 'wake', side_effect=AssertionError('Unexpected dispatcher')))

    def test_catalog_and_routing(self):
        specs = q.protocols.menu(q.catalog())
        for kind in (evaluation.TIMED, evaluation.CHECK):
            self.assertEqual(specs[kind]['resource'], 'cpu')
            self.assertEqual(specs[kind]['fields'][0]['default'], evaluation.FULL)
        self.assertIn(evaluation.TIMED, devices.REMOTE)
        self.assertNotIn(evaluation.CHECK, devices.REMOTE)
        for mode in (evaluation.FULL, evaluation.SMOKE):
            self.assertEqual(q.validate(specs[evaluation.TIMED], {'mode': mode}), {'mode': mode})
        for kind,mode in [(evaluation.CHECK, evaluation.SMOKE), (evaluation.TIMED,'custom')]:
            with self.assertRaises(ValueError):
                evaluation.validate(kind, {'mode': mode})
        with self.assertRaises(ValueError):
            q.validate(specs[evaluation.TIMED], {'mode':evaluation.FULL, 'file':'anything'})

    def test_report_api_is_scoped_to_completed_evaluation_jobs(self):
        key = held()
        jobs = report_request(kind=evaluation.TIMED)['jobs']
        self.assertEqual([(r['id'], r['state'], r['target']) for r in jobs], [(key,'Held','local')])
        self.assertEqual(report_request(kind=evaluation.CHECK)['jobs'], [])
        with self.assertRaises(ValueError):
            report_request(kind='inspect')
        with self.assertRaises(ValueError):
            report_request(kind=evaluation.TIMED, id=key)
        with q.db(True) as conn:
            q.setstate(conn,key,'Complete','Synthetic completion for file checks')
        for kind,identifier in [(evaluation.CHECK,key),(evaluation.TIMED,'missing'),(evaluation.TIMED,key)]:
            with self.assertRaises(ValueError):
                report_request(kind=kind, id=identifier)
        folder = q.folder({'id':key})
        folder.mkdir(parents=True)
        report = folder/'evaluation.json'
        report.write_bytes(b' '*4_000_001)
        with self.assertRaises(ValueError):
            report_request(kind=evaluation.TIMED, id=key)
        report.write_bytes(b'{')
        with self.assertRaises(ValueError):
            report_request(kind=evaluation.TIMED, id=key)

    def test_missing_or_changed_panel_and_artifacts(self):
        with patch.object(evaluation, 'ROOT', self.root):
            folder = evaluation.check(evaluation.TIMED)
            with self.assertRaises(ValueError):
                evaluation.validate(evaluation.TIMED, {'mode':evaluation.FULL})
            folder.mkdir()
            (folder/'panel.json').write_text('{}')
            with self.assertRaises(ValueError):
                evaluation.validate(evaluation.TIMED, {'mode':evaluation.FULL})
            (folder/'inputs.json.gz').write_bytes(b'placeholder')
            with self.assertRaises(ValueError):
                study.panel(folder)
        with self.assertRaises(ValueError):
            ssh.artifact(self.root, '../evaluation.json')
        self.assertEqual(ssh.artifact(self.root,'evaluation.json'),self.root/'evaluation.json')

    def test_worker_manifest(self):
        options = dict(mode=evaluation.SMOKE)
        req,files=ssh.payload(dict(kind=evaluation.TIMED,params=options))
        self.assertEqual(req,dict(kind=evaluation.TIMED,params=options,prepare=False))
        self.assertIn('cpu-study/panel.json',files)
        self.assertIn('cpu-study/inputs.json.gz',files)
        for key,path in files.items():
            self.assertTrue(path.is_file(),key)
            self.assertTrue((self.root/key).resolve().is_relative_to(self.root.resolve()))

    @unittest.skipUnless(TIMED, 'pass --timed to execute the local Scheduler CPU worker')
    def test_disposable_dispatch_and_report_readback(self):
        for path in SOURCE.glob('*.py'):
            shutil.copyfile(path, self.root/path.name)
        shutil.copytree(SOURCE/'cpu-study', self.root/'cpu-study')
        venv.EnvBuilder(with_pip=False).create(self.root/'.venv')
        (self.root/'.venv/Lib/site-packages/deps.pth').write_text(
            str(Path(sys.prefix)/'Lib/site-packages')+'\n')
        (self.root/'isolated-test').touch()
        subprocess.run([sys.executable, '-I', '-B', '-X', 'utf8', self.root/Path(__file__).name, '--isolated'],
                       cwd=self.root, check=True, timeout=165)

    @unittest.skipUnless(TIMED, 'pass --timed to run the packaged SSH CPU worker locally')
    def test_local_execution_of_ssh_package(self):
        folder = self.root/'jobs'/'test'
        folder.mkdir(parents=True)
        req,files=ssh.payload(dict(kind=evaluation.TIMED,params={'mode':evaluation.SMOKE}))
        for name,path in files.items():
            target=folder/name
            target.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(path,target)
        (folder/'request.json').write_text(json.dumps(req))
        subprocess.run([sys.executable,'-B','-X','utf8','worker.py','cpucheck'],cwd=folder,check=True,timeout=120)
        status=json.loads((folder/'status.json').read_bytes())
        self.assertEqual(status['state'],'done',status)
        raw=ssh.artifact(folder/'out','evaluation.json').read_bytes()
        self.assertEqual(status['files']['evaluation.json'][2],hashlib.sha256(raw).hexdigest())
        result=json.loads(raw)
        self.assertEqual(result['engines'],study.engines())
        study.validate(result,folder/'cpu-study',smoke=True)


def isolated():
    import studio_dispatch
    if (q.ROOT!=Path.cwd().resolve() or not q.HOME.is_relative_to(q.ROOT) or q.HOME.exists()
            or not (q.ROOT/'isolated-test').is_file()):
        raise RuntimeError('Disposable Scheduler only')
    q.wake=lambda:None
    key=held()
    with q.db() as conn:
        row=conn.execute(q.ROWS+' WHERE j.id=?',(key,)).fetchone()
    if (row['device'],row['state'],row['target'])!=('cpu','Held','local'):
        raise AssertionError('Unexpected placement')
    q.change('release',key)
    studio_dispatch.dispatch()
    jobs=report_request(kind=evaluation.TIMED)['jobs']
    if len(jobs)!=1 or jobs[0]['state']!='Complete' or jobs[0]['progress']!=100:
        raise AssertionError(jobs)
    result=report_request(kind=evaluation.TIMED,id=key)
    raw=(q.folder(row)/'evaluation.json').read_bytes()
    if (result['sha256']!=hashlib.sha256(raw).hexdigest() or result['report']!=json.loads(raw)
            or result['id']!=key or result['kind']!=evaluation.TIMED):
        raise AssertionError('Report identity mismatch')
    study.validate(result['report'],evaluation.check(evaluation.TIMED),smoke=True)


if __name__=='__main__':
    if sys.argv[1:]==['--isolated']:
        isolated()
    else:
        unittest.main(argv=[sys.argv[0],*(a for a in sys.argv[1:] if a!='--timed')])

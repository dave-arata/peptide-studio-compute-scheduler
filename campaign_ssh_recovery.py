"""Isolated Windows acceptance check. Real process trees, detached worker and CPU reports.

The filesystem stands in for a remote drive. Only SSH transport, the device probe
and the transport retry clock are simulated. The real queue and user profiles
are never opened. Run with the installed Scheduler's Python interpreter.
"""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import venv

ROOT=Path(__file__).resolve().parent
NODE='ssh-outage-check'


def check(ok,why):
    if not ok:
        raise AssertionError(why)


def isolated():
    check(ROOT==Path.cwd().resolve() and ROOT.name.startswith('ps-ssh-recovery-') and
          (ROOT/'.isolated').is_file(),'Disposable Scheduler only')


def until(fn,process=None,timeout=100):
    stop=time.monotonic()+timeout
    while not fn():
        if process and process.poll() is not None:
            raise RuntimeError('Coordinator stopped too early')
        if time.monotonic()>stop:
            raise TimeoutError('Recovery check timed out')
        time.sleep(.1)


def transport(ns):
    """Called only in a temporary copy of studio_ssh.py."""
    isolated()
    base=ROOT/'simulated-host'

    class Files:
        def mkdir(self,key):
            (base/key).mkdir(parents=True,exist_ok=True)

        def put(self,source,key):
            shutil.copyfile(source,base/key)

        def read(self,key):
            if (ROOT/'disconnected').exists():
                raise EOFError('Test link down')
            return (base/key).read_bytes()

        def close(self):
            pass

    def connect(d):
        check(d['id']==NODE,'Unexpected target')
        if (ROOT/'disconnected').exists():
            raise EOFError('Test link down')
        return Files()

    def launch(pc,folder,run):
        stamp=ROOT/'launch.json'
        with (ROOT/'launches.txt').open('a') as count:
            count.write(run+'\n')
        check(not stamp.exists(),'Duplicate worker launch')
        (ROOT/'disconnected').touch()
        tmp=ROOT/'launch.tmp'
        tmp.write_text(json.dumps(dict(folder=folder,run=run)))
        tmp.replace(stamp)

    class Clock:
        simulated=0

        @classmethod
        def monotonic(cls):
            return cls.simulated

        @classmethod
        def sleep(cls,delay):
            cls.simulated+=delay
            if delay==12:
                with (ROOT/'retries.txt').open('a') as retries:
                    retries.write('12\n')
            time.sleep(.07)

    ns.update(connect=connect,launch=launch,upload=lambda pc,k,data:(base/k).write_bytes(data),time=Clock)


def coordinate(mode):
    isolated()
    sys.path.insert(0,str(ROOT))
    import studio_devices as devices
    import studio_campaigns as plans
    import studio_dispatch as dispatcher
    import studio_evaluation as evaluation
    import studio_queue as q
    check(q.ROOT==ROOT and q.HOME.is_relative_to(ROOT),'Unexpected queue location')
    q.wake=lambda:None
    devices.ask=lambda *_:None
    active={}

    def pulse():
        dispatcher.tick(active)
        row,=plans.request(q,dict(op='list'))['runs']
        first,second=row['stages']
        for s in (first,second):
            check(s['state'] not in ('Failed','Interrupted','Blocked','Cancelled'),s)
        return first,second

    if mode=='start':
        registry=devices.builtin()
        registry[NODE]=dict(registry['local'],id=NODE,name='SSH fixture',user='fixture',
                            host='fixture.invalid',fingerprint='SHA256:'+'a'*43)
        with q.db(True) as c:
            q.put(c,devices.REGISTRY,json.dumps(registry))
            q.put(c,'probe_'+NODE,json.dumps(dict(checked=time.time(),available=True)))
        plan=json.loads((ROOT/'cpu-validation.pscampaign').read_bytes())
        plan['targets'].append(NODE)
        first=plan['stages'][0]
        first['target']=NODE
        first['params']['mode']=evaluation.SMOKE
        preview=plans.request(q,dict(op='preview',plan=plan))
        plans.request(q,dict(op='launch',plan=plan,token=preview['token']))
        until(lambda:'SSH disconnected' in pulse()[0]['reason'])
        first,second=pulse()
        check(not second['taskId'],'Successor launched while disconnected')
        (ROOT/'original-id').write_text(first['taskId'])
        until(lambda:(ROOT/'worker-started').exists())
        print('Stopping coordinator during SSH outage with an independent CPU worker running.',flush=True)
        # Exit before dispatcher cleanup. Closing the job object must stop only the local monitor.
        os._exit(0)
    key=(ROOT/'original-id').read_text()
    until(lambda:'SSH disconnected' in pulse()[0]['reason'])
    first,second=pulse()
    check(first['taskId']==key and not second['taskId'] and key in active,'Unexpected replacement or successor')
    (ROOT/'reattached').touch()
    until(lambda:pulse()[1]['state']=='Complete',timeout=180)
    first,second=pulse()
    with q.db() as c:
        check(c.execute('SELECT count(*) FROM jobs').fetchone()[0]==2,'Duplicate queue job')
    check(first['taskId']==key and second['taskId']!=key,'Changed identity')
    print('Both CPU stages complete, with the same parent task and one successor.',flush=True)


def run():
    with tempfile.TemporaryDirectory(prefix='ps-ssh-recovery-') as folder:
        root=Path(folder).resolve()
        for file in ROOT.glob('*.py'):
            shutil.copyfile(file,root/file.name)
        shutil.copyfile(ROOT/'examples/cpu-validation.pscampaign',root/'cpu-validation.pscampaign')
        shutil.copytree(ROOT/'cpu-study',root/'cpu-study')
        venv.EnvBuilder(with_pip=False).create(root/'.venv')
        (root/'.venv/Lib/site-packages/engine.pth').write_text(str(Path(sys.prefix)/'Lib/site-packages')+'\n')
        (root/'.isolated').touch()
        file=root/'studio_ssh.py'
        src=file.read_text(encoding='utf8')
        hook="if __name__=='__main__':"
        check(src.count(hook)==1,'Missing SSH entry point')
        file.write_text(src.replace(hook,hook+'\n    from campaign_ssh_recovery import transport\n    transport(globals())'),encoding='utf8')
        cmd=[sys.executable,'-I','-B','-X','utf8',root/Path(__file__).name]
        flags=dict(creationflags=subprocess.CREATE_NO_WINDOW)
        children=[]
        try:
            first=subprocess.Popen([*cmd,'start'],cwd=root,**flags)
            children.append(first)
            until(lambda:(root/'launch.json').exists(),first)
            stamp=json.loads((root/'launch.json').read_bytes())
            remote=root/'simulated-host'/stamp['folder']
            worker=subprocess.Popen([sys.executable,'-B','-X','utf8','worker.py',stamp['run']],cwd=remote,**flags)
            children.append(worker)
            until(lambda:(remote/'status.json').exists(),worker)
            (root/'worker-started').touch()
            check(first.wait(timeout=30)==0,'Initial coordinator failed')
            second=subprocess.Popen([*cmd,'resume'],cwd=root,**flags)
            children.append(second)
            until(lambda:(root/'reattached').exists(),second)
            check(worker.wait(timeout=120)==0,'Detached worker failed')
            until(lambda:len((root/'retries.txt').read_text().splitlines())>=32,second)
            (root/'disconnected').unlink()
            check(second.wait(timeout=200)==0,'Recovery failed')
            launch=(root/'launches.txt').read_text().splitlines()
            check(launch==[stamp['run']],'Duplicate remote launch')
            task=root/'runs/studio-queue/jobs'/(root/'original-id').read_text()
            lease=json.loads((task/'ssh-session.json').read_bytes())
            check(all(lease[k]==v for k,v in stamp.items()),'Changed run identity')
            raw=(remote/'out/evaluation.json').read_bytes()
            check(raw==(task/'evaluation.json').read_bytes(),'Downloaded report mismatch')
            print('PASS. One launch, at least 384 simulated seconds offline. Report SHA-256',hashlib.sha256(raw).hexdigest())
        except BaseException:
            for log in root.glob('runs/studio-queue/jobs/*/task.log'):
                print(log.read_text(encoding='utf8')[-1100:])
            raise
        finally:
            for p in children:
                if p.poll() is None:
                    p.kill()
                    p.wait(timeout=10)


if __name__=='__main__':
    run() if len(sys.argv)==1 else coordinate(sys.argv[1])

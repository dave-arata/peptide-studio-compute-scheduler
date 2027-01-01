"""Monitor a detached paired study and score only after every arm has terminated."""
from pathlib import Path
from hashlib import sha256
import datetime as dt
import fcntl
import json
import os
import subprocess
import sys
import time

import studio_boltz_panel as study
from studio_recovery import atomic,encode,require
from studio_boltz_worker import top,predict

root=Path(__file__).resolve().parent
work=root/'work'
tags=[(code,arm) for code in ('9EHA','8Z3J','9ZU4','8ZCI','9KH4') for arm in study.ARMS]


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def alive(pid):
    try:
        return b'runlive.sh' in Path('/proc',str(pid),'cmdline').read_bytes()
    except (FileNotFoundError,ProcessLookupError):
        return False


def collect():
    data={}
    for code,arm in tags:
        tag=code+'_'+arm
        done=work/(tag+'.done')
        if done.exists():
            raw=top(work/tag)
            require(sha256(raw).hexdigest()==done.read_text().split()[0],'Incorrect sealed file')
            data[code,arm]=raw
        elif (work/(tag+'.failed')).exists():
            data[code,arm]=None
    return data


def status(state,active,detail=''):
    completed=collect()
    d=dict(version=1,panel=study.PANEL,updated=now(),state=state,active=active,detail=detail,
           finished=len(completed),total=len(tags),records={c+'_'+a:sha256(v).hexdigest() if v else None
                                                         for (c,a),v in completed.items()})
    if state=='Complete':
        d['validation']=json.loads((work/'results.json').read_bytes())
    atomic(work/'progress.json',encode(d))


def main():
    os.chdir(root)
    work.mkdir(exist_ok=True)
    pid=int((root/'validate.pid').read_text())
    for code in study.CASES:
        require((root/(code+'.yaml')).read_bytes()==study.input_bytes(code),'Input mismatch '+code)
    subprocess.run(['sha256sum','--check','frozen_final.txt'],check=True)
    while alive(pid):
        lines=(root/'validation.log').read_text(errors='replace').splitlines()
        active=next((s.split('work/')[-1] for s in reversed(lines) if s.startswith('Starting work/')),'Starting')
        status('Running',active)
        time.sleep(20)
    for code,arm in tags:
        key=code,arm
        if key in collect():continue
        tag=code+'_'+arm
        dest=work/tag
        log=work/(tag+'.log')
        status('Running',tag)
        if log.exists():
            try:
                raw=top(dest)
            except ValueError:
                (work/(tag+'.failed')).write_text('No prediction in the original attempt.')
                continue
        else:
            try:
                raw=predict(sys.executable,root/'studio_boltz_cli.py',root/(code+'.yaml'),dest,arm,149,1,
                            'cpu',log,True)
            except Exception as exc:
                (work/(tag+'.failed')).write_text(str(exc)[:240])
                continue
        atomic(work/(tag+'.done'),(sha256(raw).hexdigest()+'  '+tag+'\n').encode())
    status('Evaluating','All predictions locked')
    sealed=collect()
    require(len(sealed)==len(tags))
    atomic(work/'sealed.json',encode({c+'_'+a:sha256(v).hexdigest() if v else None for (c,a),v in sealed.items()}))
    report=study.evaluate(sealed)
    atomic(work/'results.json',encode(report))
    import csv
    with (work/'paired.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['case','arm','status','hit','symmetry_angstrom','protein_fit_angstrom','bond_flags','sha256'])
        for r in report['rows']:
            for arm in study.ARMS:
                x=r['arms'][arm]
                writer.writerow([r['code'],arm,x['status'],x['hit'],x['rmsd'],x['fit'],x['bondFlags'],x['sha256']])
    status('Complete','')
    print('All arms recorded, evaluation saved',now(),flush=True)


if __name__=='__main__':
    with (root/'watch.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:main()
        except Exception as exc:
            status('Stopped','',str(exc)[:200])
            raise

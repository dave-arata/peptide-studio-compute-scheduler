"""Opt-in integration check of one detached CPU worker on an authorized Windows SSH node.

The normal coordinator, queue, task, status handling, transfer checks and worker
run in temporary workspaces. A pinned system OpenSSH client supplies the real
SFTP stream. Only that stream is closed. No adapter changes, server changes,
account creation, credential reads or writes to established queues are needed.
Run with the Scheduler Python environment and --help for explicit connection
settings. The target must already have the Windows Scheduler Python runtime.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import uuid
import venv

ROOT=Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
import campaign_ssh_recovery as campaign
from campaign_ssh_recovery import check, until
import pc_link
import paramiko


class Stream:
    """Paramiko SFTP packet framing over a pinned OpenSSH subprocess."""
    def __init__(self,args):
        self.p=subprocess.Popen([args[0],'-s',*args[1:],'sftp'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL,creationflags=subprocess.CREATE_NO_WINDOW,bufsize=0)

    def get_name(self):
        return 'disposable-monitor'

    def send(self,b):
        return self.p.stdin.write(b)

    def recv(self,n):
        return self.p.stdout.read(n)

    def close(self):
        if self.p.poll() is None:
            self.p.terminate()
            self.p.wait(timeout=12)
        self.p.stdin.close()
        self.p.stdout.close()


class Desktop(pc_link.PC):
    linux=False
    node='windows'
    python='AppData/Local/Programs/Peptide Studio Compute Scheduler/.venv/Scripts/python.exe'

    def __init__(self,cfg):
        self.prefix=cfg['prefix']
        check(re.fullmatch('Peptide-check-[0-9a-f]{32}',self.prefix),'Unexpected test workspace')
        self.args=['ssh.exe','-o','BatchMode=yes','-o','IdentitiesOnly=yes',
                   '-o','ConnectTimeout=8','-o','StrictHostKeyChecking=yes',
                   '-o','UserKnownHostsFile="'+cfg['known']+'"','-i',cfg['identity'],
                   '-p',str(cfg['port']),'-l',cfg['user'],cfg['host']]
        self.stream=Stream(self.args)
        try:
            self.sftp=paramiko.SFTPClient(self.stream)
            self.root=self.sftp.normalize('.').rstrip('/')+'/'+self.prefix
        except BaseException:
            self.stream.close()
            raise

    def close(self):
        self.stream.close()

    def _command(self,command,timeout):
        result=subprocess.run([*self.args,command],capture_output=True,stdin=subprocess.DEVNULL,
                              timeout=timeout,creationflags=subprocess.CREATE_NO_WINDOW)
        check(result.returncode==0,'Remote PowerShell check failed')
        return result.stdout.decode().strip()

    def powershell(self,script,timeout=30):
        # Redirect the launcher's one hard-coded job path into our private directory.
        return super().powershell(script.replace("'PeptideStudio/jobs/", "'"+self.prefix+"/jobs/"),timeout)


def connect():
    campaign.isolated()
    cfg=json.loads((ROOT/'target-check.json').read_bytes())
    return Desktop(cfg)


def transport(ns):
    campaign.isolated()
    real_launch=ns['launch']
    def opened(device):
        check(device['id']==campaign.NODE,'Unexpected device')
        if (ROOT/'unplugged').is_file():
            raise EOFError('Isolated monitor unavailable')
        return connect()

    def launch(pc,folder,run):
        # The exclusive marker also stops an accidental duplicate in the test.
        with (ROOT/'launched').open('x') as handle:
            handle.write(json.dumps(dict(folder=folder,run=run)))
        real_launch(pc,folder,run)
        def started():
            try:
                status=json.loads(pc.read(folder+'/status.json'))
            except FileNotFoundError:
                return False
            check(status['run']==run and status['state']=='running','Worker was not running at disconnection')
            (ROOT/'worker-started').write_text(str(status['pid']))
            return True
        until(started,timeout=30)
        (ROOT/'unplugged').touch()
        pc.close()
        check(pc.stream.p.poll() is not None,'Dedicated SSH session did not close')
        # Signal the same transport failure raised by a lost acknowledgement.
        raise EOFError('Closed dedicated SSH monitor')
    ns.update(connect=opened,launch=launch)


def retire(pc):
    """Delete only the owned random directory after the worker has exited."""
    base=pc.root
    check(pc.sftp.normalize(base)==base and base.endswith('/'+pc.prefix),'Unexpected workspace path')
    def clean(directory):
        check(directory==base or directory.startswith(base+'/'),'Outside workspace')
        for entry in pc.sftp.listdir_attr(directory):
            name=entry.filename
            check(name not in ('.','..') and re.fullmatch(r'[\w.-]+',name),'Unrecognized file')
            f=directory+'/'+name
            if stat.S_ISDIR(entry.st_mode):
                check(pc.sftp.normalize(f)==f,'Unexpected directory alias')
                clean(f)
            else:
                check(stat.S_ISREG(entry.st_mode),'Refusing unexpected file type')
                pc.sftp.remove(f)
        pc.sftp.rmdir(directory)
    clean(base)


def run(cfg):
    cfg.update(prefix='Peptide-check-'+uuid.uuid4().hex)
    with tempfile.TemporaryDirectory(prefix='ps-ssh-recovery-') as folder:
        root=Path(folder).resolve()
        for file in ROOT.glob('*.py'):
            shutil.copyfile(file,root/file.name)
        shutil.copyfile(ROOT/'examples/cpu-validation.pscampaign',root/'cpu-validation.pscampaign')
        shutil.copytree(ROOT/'cpu-study',root/'cpu-study')
        venv.EnvBuilder(with_pip=False).create(root/'.venv')
        (root/'.venv/Lib/site-packages/engine.pth').write_text(str(Path(sys.prefix)/'Lib/site-packages')+'\n')
        (root/'.isolated').touch()
        (root/'target-check.json').write_text(json.dumps(cfg))
        file=root/'studio_ssh.py'
        src=file.read_text(encoding='utf8')
        hook="if __name__=='__main__':"
        check(src.count(hook)==1,'Unexpected SSH entry point')
        file.write_text(src.replace(hook,hook+'\n    from monitor_handoff import transport\n    transport(globals())'),encoding='utf8')
        cmd=[sys.executable,'-I','-B','-X','utf8',root/'campaign_ssh_recovery.py']
        flags=dict(creationflags=subprocess.CREATE_NO_WINDOW)
        children=[]
        pc=Desktop(cfg)
        try:
            check(pc.powershell("& (Join-Path $HOME '"+pc.python+"') -I -B -c 'import numpy, scipy; print(123)'")=='123',
                  'Existing Scheduler runtime with NumPy and SciPy required')
            pc.sftp.mkdir(pc.root)
        finally:
            pc.close()
        try:
            first=subprocess.Popen([*cmd,'start'],cwd=root,**flags)
            children.append(first)
            check(first.wait(timeout=100)==0,'Initial coordinator failed')
            check((root/'unplugged').is_file(),'Monitor disconnection was not recorded')
            stamp=json.loads((root/'launched').read_bytes())
            pid=int((root/'worker-started').read_text())
            print('Remote CPU worker confirmed running when its monitor was disconnected.',flush=True)
            second=subprocess.Popen([*cmd,'resume'],cwd=root,**flags)
            children.append(second)
            until(lambda:(root/'reattached').exists(),second)
            time.sleep(15)  # Withhold only the test transport for one full retry.
            (root/'unplugged').unlink()
            check(second.wait(timeout=210)==0,'Coordinator did not finish')
            task=root/'runs/studio-queue/jobs'/(root/'original-id').read_text()
            lease=json.loads((task/'ssh-session.json').read_bytes())
            check(all(lease[k]==v for k,v in stamp.items()),'Changed run identity')
            pc=Desktop(cfg)
            try:
                remote=stamp['folder']
                status=json.loads(pc.read(remote+'/status.json'))
                check(status['state']=='done' and status['pid']==pid and status['run']==stamp['run'],
                      'Worker process did not survive disconnection')
                raw=pc.read(remote+'/out/evaluation.json')
                check(raw==(task/'evaluation.json').read_bytes(),'Report mismatch')
                print('PASS. One launch, same PID, resumed monitor and successor. CPU report SHA-256',
                      hashlib.sha256(raw).hexdigest())
            finally:
                pc.close()
        except BaseException:
            for log in root.glob('runs/studio-queue/jobs/*/task.log'):
                print(log.read_text(encoding='utf8')[-850:])
            raise
        finally:
            for p in children:
                if p.poll() is None:
                    p.kill()
                    p.wait(timeout=10)
            pc=Desktop(cfg)
            try:
                if (root/'launched').exists():
                    stamp=json.loads((root/'launched').read_bytes())
                    status=json.loads(pc.read(stamp['folder']+'/status.json'))
                    check(status['state'] in ('done','failed') and status['run']==stamp['run'],
                          'Worker may still be active. Leaving the disposable directory intact.')
                retire(pc)
                print('Removed disposable remote directory.')
            finally:
                pc.close()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--host',required=True)
    parser.add_argument('--user',required=True)
    parser.add_argument('--port',type=int,default=22)
    parser.add_argument('--known',required=True,help='Pinned OpenSSH known_hosts file')
    parser.add_argument('--identity',required=True,help='OpenSSH identity file')
    cfg=vars(parser.parse_args())
    check(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.-]*',cfg['host']) and
          re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*',cfg['user']) and
          1<=cfg['port']<=65535,'Invalid host, port or account')
    for k in ('known','identity'):
        p=Path(cfg[k]).resolve()
        check(p.is_file() and '"' not in str(p) and '%' not in str(p),'Invalid SSH settings')
        cfg[k]=p.as_posix()
    run(cfg)

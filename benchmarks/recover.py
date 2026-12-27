"""Run the fixed BRD4 pose benchmark in a fresh, local Windows Scheduler."""
import argparse
from hashlib import sha256
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import venv
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
DATA = HERE/'fixtures'
IDS = ('4BJX', '4LRG', '4CLB')
ANCHORS = {(81, 'CZ2'), (97, 'OH'), (140, 'ND2'), (146, 'CD1')}
SETTINGS = dict(chains=['A'], size=[26, 26, 26], seeds=[127, 811], modes=9,
                exhaustiveness=2, energy_range=4, reference=False, geometry='generate')
FLEX_ID = '4LRG'
FLEX_SITE = 'A:146'


def verify_inputs():
    expected = json.loads((DATA/'manifest.json').read_bytes())['fixture_sha256']
    if set(expected) != {code + suffix for code in IDS for suffix in ('.pdb', '-input.mol', '-reference.mol')}:
        raise ValueError('The fixture manifest is incomplete.')
    for filename, digest in expected.items():
        if sha256((DATA/filename).read_bytes()).hexdigest() != digest:
            raise ValueError('Unexpected fixture contents for '+filename)


def center(pdb, anchors=ANCHORS):
    """Use only predeclared protein atoms to specify the known site."""
    atoms = {(int(line[22:26]), line[12:16].strip()): line for line in pdb.splitlines()
             if line.startswith('ATOM  ')}
    return [round(sum(float(atoms[key][i:i+8]) for key in sorted(anchors))/len(anchors), 3)
            for i in (30, 38, 46)]


def submit(receptor, ligand, data=None, anchors=ANCHORS):
    if data is None:
        data = DATA
    pdb = (data/(receptor+'.pdb')).read_text(encoding='ascii')
    graph = (data/(ligand+'-input.mol')).read_text(encoding='ascii')
    return dict(action='submit', title=receptor, pdb=pdb, revision=0, target='local',
                lineage=sha256(receptor.encode('ascii')).hexdigest(),
                settings=dict(SETTINGS, name=ligand, ligand=graph, center=center(pdb, anchors)))


def run_isolated(folder, control):
    """No personal data, server registrations, device config or live queue."""
    import studio_queue as q
    import studio_ligand as lig
    import studio_dispatch as dispatch

    root = Path.cwd()
    if (q.ROOT != root or root == SOURCE or not q.HOME.is_relative_to(root) or
            q.HOME.exists() or not (root/'benchmark-only').is_file()):
        raise RuntimeError('Refusing to run outside a fresh benchmark copy.')
    requests = json.loads((root/'benchmark-only').read_bytes())
    with patch.object(q, 'wake'):
        for request in requests:
            if request.get('action') == 'local-control':
                from local_control import queue_control
                queue_control(q, dispatch, request, folder)
                continue
            r, l = request['title'], request['settings']['name']
            if control:
                request['settings']['flex'] = [FLEX_SITE]
            print('CPU Vina', r, '<-', l, flush=True)
            job = lig.request(q, request)
            if job['state'] != 'Held':
                raise RuntimeError('Unexpected Scheduler state.')
            key = job['id']
            q.change('release', key)
            dispatch.dispatch()
            with q.db() as connection:
                row = lig.link.one(connection, key)
            if row['state'] != 'Complete':
                raise RuntimeError((q.folder(row)/'task.log').read_text(encoding='utf8')[-1800:])
            result = lig.request(q, dict(request, action='result', job=key))
            clean = dict(receptor=r, ligand=l, center=request['settings']['center'],
                         poses=result['poses'], engine=result['engine'])
            name = 'paired.json' if control else f'{r}-{l}.json'
            (folder/name).write_text(json.dumps(clean), encoding='utf8')


def execute(output, control=False, *, panel=None):
    """Run private workers pointing only at the installed scientific packages."""
    if panel is None:
        verify_inputs()
        pairs = [(FLEX_ID, FLEX_ID)] if control else itertools.product(IDS, repeat=2)
        requests = [submit(r, l) for r, l in pairs]
    elif panel == 'cdk2' and not control:
        from cdk2_panel import requests_for_panel
        requests = requests_for_panel()
    elif panel in ('cdk2-effort', 'cdk2-shape') and not control:
        from cdk2_diagnosis import requests_for_control
        requests = requests_for_control(panel[5:])
    elif panel == 'cdk2-local' and not control:
        from cdk2_diagnosis import local_controls
        requests = local_controls()
    else:
        raise ValueError('Unknown benchmark or unsupported control.')
    env = Path(sys.prefix)
    if not (env/'Scripts/vina.exe').is_file():
        raise SystemExit('Run with the Scheduler docking Python and installed Vina.')
    if not control:
        output.mkdir()
    elif (output/'paired.json').exists():
        raise FileExistsError('This folder already contains a paired control.')
    with tempfile.TemporaryDirectory(prefix='ps-recovery-') as td:
        root = Path(td)
        for path in SOURCE.glob('*.py'):
            if path.name.startswith('studio_') or path.name in ('gpu.py', 'pc_link.py', 'worker.py', 'interactive_idle.py'):
                shutil.copyfile(path, root/path.name)
        if panel == 'cdk2-local':
            # This one-off control lives in the disposable queue only.
            shutil.copyfile(HERE/'local_control.py', root/'local_control.py')
            with (root/'studio_queue.py').open('a', encoding='utf8') as stream:
                stream.write("\nMODULES += ('local_control',)\n")
        venv.EnvBuilder(with_pip=False).create(root/'.dockenv')
        site = root/'.dockenv/Lib/site-packages'
        packages = [env/'Lib/site-packages', SOURCE/'.venv/Lib/site-packages']
        (site/'engine.pth').write_text(''.join(str(path)+'\n' for path in packages))
        shutil.copyfile(env/'Scripts/vina.exe', root/'.dockenv/Scripts/vina.exe')
        (root/'benchmark-only').write_bytes(json.dumps(requests).encode('ascii'))
        bootstrap = ('import runpy,sys; sys.path.insert(0, "."); '
                     'runpy.run_path(sys.argv[1])["run_isolated"](__import__("pathlib").Path(sys.argv[2]), sys.argv[3] == "1")')
        subprocess.run([str(root/'.dockenv/Scripts/python.exe'), '-I', '-B', '-X', 'utf8', '-c',
                        bootstrap, str(Path(__file__).resolve()), str(output), str(int(control))], check=True, cwd=root,
                       env=dict(os.environ, CUDA_VISIBLE_DEVICES='-1', OMP_NUM_THREADS='1',
                                OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1'), timeout=7200)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New, empty output directory')
    out = parser.parse_args().output.resolve()
    if out.exists():
        parser.error('Use a new folder to protect earlier results.')
    execute(out)
    execute(out, control=True)
    from evaluate import evaluate
    evaluate(out)

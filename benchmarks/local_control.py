"""Benchmark-only Scheduler plugin for re-scoring and short local searches."""
import json
from pathlib import Path
import re
import subprocess
import sys
from hashlib import sha256


def specs():
    return [dict(id='reference_control', title='Reference and top pose controls',
                 resource='cpu', env='dock',
                 fields=[dict(key='input', label='Control', kind='file', default='')])]


def queue_control(q, dispatch, request, folder):
    name = request['pair']
    if not re.fullmatch('1E1[VX]-1E1[VX]', name):
        raise ValueError('Unexpected pair')
    print('Local CPU reference check', name, flush=True)
    source = Path.cwd()/(name+'.json')
    source.write_bytes(json.dumps(request, sort_keys=True).encode())
    job = q.submit(dict(kind='reference_control', hold=True, target='local', params=dict(input=str(source))))
    q.change('release', job['id'])
    dispatch.dispatch()
    with q.db() as db:
        row = db.execute(q.ROWS+' WHERE j.id=?', (job['id'],)).fetchone()
    out = q.folder(row)
    if row['state'] != 'Complete':
        raise RuntimeError((out/'task.log').read_text(encoding='utf8')[-1800:])
    with (folder/(name+'.json')).open('xb') as f:
        f.write((out/'check.json').read_bytes())


def run(kind, p, out):
    import studio_docking as dock
    import studio_ligand as lig
    import studio_screening as screen
    import meeko
    import rdkit

    raw = Path(p['input']).read_bytes()
    trial = json.loads(raw)
    (out/'chain.pdb').write_text(trial['pdb'], encoding='ascii')
    dock.child([sys.executable, '-B', '-m', 'meeko.cli.mk_prepare_receptor',
                '--read_pdb', 'chain.pdb', '-o', 'target', '-p'], out)
    versions = dict(meeko=meeko.__version__, rdkit=rdkit.__version__,
                    vina_sha256=sha256(dock.VINA.read_bytes()).hexdigest())
    result = dict(input_sha256=sha256(raw).hexdigest(), engine=versions, starts={})
    for key, block in trial['starts'].items():
        src = out/'start.mol'
        src.write_text(block, encoding='ascii')
        screen._ligands(dict(ligand_file=str(src), geometry=screen.KEEP), out, progress=False)
        ligand = out/'ready/ligand_00001.pdbqt'
        convert = lig._converter(src, ligand)
        measure = dict(prepared=convert(ligand.read_text('ascii')))
        for mode in ('score_only', 'local_only'):
            args = [str(dock.VINA), '--receptor', 'target.pdbqt', '--ligand', str(ligand),
                    '--cpu', '1', '--seed', '127', '--'+mode]
            for field in ('center', 'size'):
                for axis, x in zip('xyz', trial[field]):
                    args += ['--'+field+'_'+axis, str(x)]
            if mode == 'local_only':
                args += ['--out', 'optimized.pdbqt']
            proc = subprocess.run(args, cwd=out, check=True, text=True, capture_output=True, timeout=90)
            match = re.search(r'Estimated Free Energy of Binding\s*:\s*([-+\d.]+)', proc.stdout)
            if not match:
                raise ValueError(proc.stdout[-950:])
            measure[mode] = float(match[1])
        measure['optimized'] = convert((out/'optimized.pdbqt').read_text('ascii'))
        result['starts'][key] = measure
    (out/'check.json').write_bytes((json.dumps(result, sort_keys=True)+'\n').encode('ascii'))

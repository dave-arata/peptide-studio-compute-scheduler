"""A fixed second target for experimental pose recovery, separate from BRD4."""
import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
from urllib.request import urlopen

import recover

HERE = Path(__file__).resolve().parent / 'cdk2'
DATA = HERE / 'fixtures'
CASES = {'1E1V': 'CMG', '1E1X': 'NW1'}
ANCHORS = [(18, 'O'), (33, 'NZ'), (83, 'O'), (134, 'CG')]
SITES = 290
PLAN = dict(target='CDK2', cases=CASES, anchors=[[n, a] for n, a in ANCHORS],
            settings=recover.SETTINGS, ca_count=SITES, threshold_A=2, top_n=5,
            clash_rule='heavy atom pairs strictly below 2 A, diagnostic only')


def rebuild(folder, read):
    """Only derive protein and 2D graph as search inputs. Preserve reference independently."""
    import gemmi
    from rebuild_inputs import ligand, xyz
    folder.mkdir(parents=True)
    source = {}
    derived = {}

    def fetch(uri):
        raw = read(uri)
        source[uri] = sha256(raw).hexdigest()
        return raw.decode('utf8')

    def save(name, text):
        raw = text.encode('ascii')
        derived[name] = sha256(raw).hexdigest()
        (folder/name).write_bytes(raw)

    for entry, code in CASES.items():
        pdb = fetch(f'https://files.rcsb.org/download/{entry}.pdb')
        ccd = gemmi.cif.read_string(fetch(f'https://files.rcsb.org/ligands/download/{code}.cif')).sole_block()
        protein, coords = [], {}
        for line in pdb.splitlines():
            if not line.startswith(('ATOM  ', 'HETATM')) or line[21] != 'A' or line[76:78].strip() in ('H', 'D'):
                continue
            name = line[12:16].strip()
            if line.startswith('ATOM  ') and name != 'OXT':
                if line[16] != ' ' or float(line[54:60]) != 1:
                    raise ValueError('Resolve receptor alternate positions or missing occupancy')
                protein.append(line.rstrip())
            if line.startswith('HETATM') and line[17:20] == code and int(line[22:26]) == 401:
                if line[16] != ' ' or name in coords or float(line[54:60]) != 1:
                    raise ValueError('Ambiguous ligand coordinates')
                coords[name] = xyz(line)
        if len(protein) != 2334 or len({s[12:27] for s in protein}) != 2334 or len(coords) != 18:
            raise ValueError('Unexpected atom inventory')
        if [int(s[22:26]) for s in protein if s[12:16] == ' CA '] != list(range(1, 36)) + list(range(44, 299)):
            raise ValueError('Unexpected observed chain A positions')
        graph, observed = ligand(ccd, code, coords)
        save(entry+'.pdb', '\n'.join(protein+['TER', 'END', '']))
        save(entry+'-input.mol', graph)
        save(entry+'-reference.mol', observed)
    return dict(source_sha256=source, fixture_sha256=derived, plan=PLAN)


def requests_for_panel():
    raw = (DATA/'manifest.json').read_bytes()
    if sha256(raw).hexdigest() != '05e37018642711fb648034b7e21ca633f22def1b5798c192d36fd66a2845471e':
        raise ValueError('Frozen input manifest changed')
    frozen = json.loads(raw)
    if PLAN != frozen['plan']:
        raise ValueError('Unexpected benchmark plan')
    names = [entry+s for entry in CASES for s in ('.pdb', '-input.mol', '-reference.mol')]
    if {n: sha256((DATA/n).read_bytes()).hexdigest() for n in names} != frozen['fixture_sha256']:
        raise ValueError('Fixture checksum mismatch')
    return [recover.submit(r, l, DATA, ANCHORS) for r, l in itertools.product(CASES, repeat=2)]


def check_clashes(protein, poses):
    """Independent brute-force validation of the Scheduler's spatial grid."""
    import numpy as np
    from rdkit import Chem
    xyz = np.asarray([[float(line[k:k+8]) for k in (30, 38, 46)]
                      for line in protein.splitlines() if line.startswith('ATOM  ')])
    quantized = np.rint(xyz * 10000).astype(np.int64)
    for pose in poses:
        ligand = Chem.MolFromMolBlock(pose['mol']).GetConformer().GetPositions()
        delta = quantized[:, None, :] - np.rint(ligand * 10000).astype(np.int64)[None, :, :]
        count = int((np.sum(delta ** 2, axis=2) < 20000 ** 2).sum())
        if pose.get('clashPairs') != count:
            raise ValueError('Incorrect severe contact count')


def audit(folder, *, check=True):
    import evaluate
    if PLAN['threshold_A'] != evaluate.CUTOFF or PLAN['top_n'] != evaluate.TOP_N:
        raise ValueError('Changed evaluation criteria')
    raw_files, inputs, cases, poses, searches = {}, {}, [], [], []
    engine = None
    for request in requests_for_panel():
        settings = request['settings']
        r, l = request['title'], settings['name']
        filename = f'{r}-{l}.json'
        raw = (folder/filename).read_bytes()
        raw_files[filename] = sha256(raw).hexdigest()
        result = json.loads(raw)
        if engine is None:
            engine = result['engine']
        if (result['engine'] != engine or engine['geometry'] != 'generate' or engine.get('flex') or
                engine['conformer_seed'] != 73291 or engine['clash_cutoff_A'] != 2 or
                result['center'] != settings['center'] or (result['receptor'], result['ligand']) != (r, l)):
            raise ValueError('Docking protocol or pair mismatch')
        if r == l:
            inputs[r] = dict(pdb=request['pdb'], input=settings['ligand'], name=CASES[r])
        rows, runs = evaluate.measure(result, data=DATA, count=SITES)
        check_clashes(request['pdb'], result['poses'])
        by_rank = {(p['seed'], p['rank']): p for p in result['poses']}
        shown = []
        for row in rows:
            pose = by_rank[row['seed'], row['rank']]
            row['clashPairs'] = pose['clashPairs']
            shown.append(dict(row, mol=pose['mol']))
        for run in runs:
            recovered = [x['rank'] for x in rows if x['seed'] == run['seed'] and x['recovered']]
            run['first_hit'] = min(recovered) if recovered else None
            run['rank1_clash_pairs'] = by_rank[run['seed'], 1]['clashPairs']
        ref, fit_error = evaluate.reference(r, l, DATA, SITES)
        cases.append(dict(id=f'{r}-{l}', method=runs[0]['test'], receptor=r, ligand=l,
                          reference=ref, caFit=round(fit_error, 5),
                          settings=dict(recover.SETTINGS, center=settings['center'], flex=[]),
                          poses=shown, searches=runs))
        poses.extend(rows)
        searches.extend(runs)
    receipt = dict(input_manifest_sha256=sha256((DATA/'manifest.json').read_bytes()).hexdigest(),
                   raw_sha256=raw_files)
    files = {'protocol.json': (json.dumps(receipt, sort_keys=True, indent=2)+'\n').encode('ascii'),
             'poses.csv': evaluate.table(poses), 'searches.csv': evaluate.table(searches)}
    for name, contents in files.items():
        if check:
            if contents != (folder/name).read_bytes():
                raise ValueError('Changed results or measurements for '+name)
        else:
            with (folder/name).open('xb') as f:
                f.write(contents)
    return dict(version=1, target='CDK2', inputs=inputs, cases=cases, threshold=evaluate.CUTOFF,
                top=evaluate.TOP_N, paired=[])


def serialize(bundle):
    return (json.dumps(bundle, sort_keys=True, ensure_ascii=True, separators=(',', ':'),
                       allow_nan=False) + '\n').encode('ascii')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument('--run', type=Path, help='New output directory for eight Scheduler searches')
    actions.add_argument('--rebuild', type=Path, help='Download from wwPDB and verify in a new directory')
    actions.add_argument('--write-example', type=Path, help='New Designer pose-recovery-2.json path')
    actions.add_argument('--check-example', type=Path, help='Compare a Designer example with stored results')
    args = parser.parse_args()
    if args.rebuild:
        rebuilt = rebuild(args.rebuild, lambda url: urlopen(url, timeout=30).read())
        if rebuilt != json.loads((DATA/'manifest.json').read_bytes()):
            raise SystemExit('Source, fixtures or plan changed.')
        print('All sources and derived inputs match.')
    else:
        if args.run:
            recover.execute(args.run.resolve(), panel='cdk2')
            panel = audit(args.run, check=False)
        else:
            panel = audit(HERE/'results')
        if args.write_example:
            with args.write_example.open('xb') as out:
                out.write(serialize(panel))
        elif args.check_example and args.check_example.read_bytes() != serialize(panel):
            raise SystemExit('Unexpected Designer example content.')
        for method in ('redock', 'crossdock'):
            runs = [r for c in panel['cases'] if c['method'] == method for r in c['searches']]
            print(method, len(runs), 'searches, rank 1 hits', sum(r['rank1_hit'] for r in runs),
                  'top 5 hits', sum(r['top5_hit'] for r in runs))

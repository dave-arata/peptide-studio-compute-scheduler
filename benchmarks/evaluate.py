"""Measure the fixed BRD4 panel using matched receptor Cα coordinates."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import itertools
import json
import math
from pathlib import Path
import statistics
import sys

import numpy as np
from rdkit import Chem

from recover import DATA, FLEX_ID, FLEX_SITE, IDS, SETTINGS, SOURCE, submit, verify_inputs

sys.path.insert(0, str(SOURCE))
from studio_pose import comparator

CUTOFF = 2.0
TOP_N = 5


def protein_fit(source, target, count=125):
    """Row coordinates: fitted = xyz @ rotation + shift. No ligand fitting."""
    def trace(pdb):
        rows = [ln for ln in pdb.splitlines() if ln.startswith('ATOM  ') and ln[12:16] == ' CA ']
        return [ln[17:27] for ln in rows], np.asarray([[float(ln[i:i+8]) for i in (30, 38, 46)]
                                                       for ln in rows])
    left, x = trace(source)
    right, y = trace(target)
    if left != right or len(left) != count or len(set(left)) != count:
        raise ValueError(f'Expected the same {count} chain A positions for every comparison.')
    x0, y0 = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x - x0).T @ (y - y0))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    shift = y0 - x0 @ rotation
    rmsd = np.sqrt(np.mean(np.sum((x @ rotation + shift - y) ** 2, axis=1)))
    return rotation, shift, float(rmsd)


def reference(r, l, data=DATA, count=125):
    """Map the observed pose from its own crystal into the test receptor frame."""
    rotation, shift, error = protein_fit((data/(l+'.pdb')).read_text(), (data/(r+'.pdb')).read_text(), count)
    ref = Chem.MolFromMolFile(str(data/(l+'-reference.mol')))
    conf = ref.GetConformer()
    expected = conf.GetPositions() @ rotation + shift
    for i, position in enumerate(expected):
        conf.SetAtomPosition(i, position)
    return Chem.MolToMolBlock(ref), error


def load_pair(folder, r, l):
    result = json.loads((folder/f'{r}-{l}.json').read_bytes())
    if (result['receptor'] != r or result['ligand'] != l or result['center'] !=
            submit(r, l)['settings']['center'] or result['engine']['geometry'] != 'generate'):
        raise ValueError('Unexpected receptor, ligand, box center or starting geometry.')
    return result


def measure(result, *, data=DATA, count=125):
    r, l = result['receptor'], result['ligand']
    ref, fit_error = reference(r, l, data, count)
    compare = comparator(ref)
    xyz = Chem.MolFromMolBlock(ref).GetConformer().GetPositions()
    inside = bool(np.all(np.abs(xyz - result['center']) <= np.array(SETTINGS['size']) / 2))
    kind = 'redock' if r == l else 'crossdock'
    rows, searches = [], []
    for seed in SETTINGS['seeds']:
        poses = [p for p in result['poses'] if p['seed'] == seed]
        if not 1 <= len(poses) <= SETTINGS['modes']:
            raise ValueError('Missing poses or unexpected count.')
        errors = []
        for rank, pose in enumerate(poses, 1):
            if pose['rank'] != rank or not math.isfinite(pose['score']):
                raise ValueError('Missing rank or invalid Vina score.')
            pos = Chem.MolFromMolBlock(pose['mol']).GetConformer().GetPositions()
            error = compare(pose['mol'])
            ordered = float(np.sqrt(np.mean(np.sum((pos-xyz)**2, axis=1))))
            if error > ordered + 1e-6:
                raise ValueError('Identity mapping is missing.')
            errors.append(error)
            rows.append(dict(test=kind, receptor=r, ligand=l, seed=seed, rank=rank,
                             vina_kcal_mol=pose['score'], ordered_A=round(ordered, 5),
                             symmetry_A=round(error, 5), recovered=int(error <= CUTOFF)))
        searches.append(dict(test=kind, receptor=r, ligand=l, seed=seed, modes=len(poses),
                             ca_fit_A=round(fit_error, 5), inside_box=int(inside),
                             rank1_A=round(errors[0], 5), best5_A=round(min(errors[:TOP_N]), 5),
                             best_any_A=round(min(errors), 5), rank1_hit=int(errors[0] <= CUTOFF),
                             top5_hit=int(min(errors[:TOP_N]) <= CUTOFF)))
    if len(rows) != len(result['poses']):
        raise ValueError('Unexpected seed.')
    return rows, searches


def table(rows):
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode('ascii')


def report(folder):
    verify_inputs()
    # Read only complete panels. No tuning, exclusions or inferred missing poses.
    pairs = [load_pair(folder, r, l) for r, l in itertools.product(IDS, repeat=2)]
    rows, searches = [], []
    for pair in pairs:
        if pair['engine'] != pairs[0]['engine']:
            raise ValueError('Mixed software versions.')
        poses, runs = measure(pair)
        rows.extend(poses)
        searches.extend(runs)
    return rows, searches


def protocol(folder):
    inputs = (DATA/'manifest.json').read_bytes()
    names = [f'{r}-{l}.json' for r, l in itertools.product(IDS, repeat=2)] + ['paired.json']
    return dict(settings=SETTINGS, paired_receptor=FLEX_ID, paired_residue=FLEX_SITE,
                threshold_A=CUTOFF, top_n=TOP_N,
                input_manifest_sha256=sha256(inputs).hexdigest(),
                raw_sha256={name: sha256((folder/name).read_bytes()).hexdigest() for name in names})


def paired(folder):
    """One matched sensitivity check, excluded from all rigid success counts."""
    control = json.loads((folder/'paired.json').read_bytes())
    rigid = load_pair(folder, FLEX_ID, FLEX_ID)
    if (any(control[k] != rigid[k] for k in ['receptor', 'ligand', 'center']) or
            control['engine'].get('flex') != [FLEX_SITE] or
            any(control['engine'][k] != rigid['engine'][k] for k in
                ['vina_sha256', 'meeko', 'rdkit', 'geometry', 'conformer_seed'])):
        raise ValueError('Unexpected paired geometry, engine or movable residue.')
    chain, num = FLEX_SITE.split(':')
    fixed = {ln[12:16].strip(): [float(ln[i:i+8]) for i in (30, 38, 46)]
             for ln in (DATA/(FLEX_ID+'.pdb')).read_text().splitlines()
             if ln.startswith('ATOM  ') and ln[21] == chain and int(ln[22:26]) == int(num)
             and ln[12:16].strip() not in ['N', 'CA', 'C', 'O']}
    movement = {}
    for pose in control['poses']:
        flex = pose['flex']
        if (len(flex) != len(fixed) or set(fixed) != {a['name'] for a in flex} or
                any(a['chain'] != chain or a['number'] != int(num) for a in flex)):
            raise ValueError('Missing or changed side chain.')
        positions = {a['name']: [a[axis] for axis in 'xyz'] for a in flex}
        shift = {name: math.dist(fixed[name], positions[name]) for name in fixed}
        if not all(map(math.isfinite, shift.values())) or shift['CB'] > 0.002:
            raise ValueError('Invalid coordinates or displaced anchor.')
        movement[pose['seed'], pose['rank']] = max(shift.values())
    baseline = measure(rigid)[1]
    mobile = measure(control)[1]
    return [dict(seed=x['seed'], site=FLEX_SITE, rigid_rank1_A=x['rank1_A'],
                 moving_rank1_A=y['rank1_A'], rigid_best5_A=x['best5_A'],
                 moving_best5_A=y['best5_A'], rank1_max_atom_shift_A=round(movement[x['seed'], 1], 5))
            for x, y in zip(baseline, mobile)]


def evaluate(folder, check=False):
    plan = protocol(folder)
    manifest = folder/'protocol.json'
    if check and plan != json.loads(manifest.read_bytes()):
        raise ValueError('Different settings, inputs or pose files.')
    rows, searches = report(folder)
    for name, values in [('poses.csv', rows), ('searches.csv', searches), ('paired.csv', paired(folder))]:
        output = folder/name
        data = table(values)
        if check:
            if output.read_bytes() != data:
                raise ValueError('Different measurements in '+name)
        else:
            output.write_bytes(data)
    if not check:
        manifest.write_bytes((json.dumps(plan, sort_keys=True, indent=2)+'\n').encode('ascii'))
    for kind in ['redock', 'crossdock']:
        runs = [s for s in searches if s['test'] == kind]
        print(kind, 'searches', len(runs), 'rank 1 hits', sum(s['rank1_hit'] for s in runs),
              'top 5 hits', sum(s['top5_hit'] for s in runs),
              'median rank 1 RMSD (A)', round(statistics.median(s['rank1_A'] for s in runs), 3))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--check', action='store_true', help='Verify stored tables without rewriting them')
    args = parser.parse_args()
    evaluate(args.folder, args.check)

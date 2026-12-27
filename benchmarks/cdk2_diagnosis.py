"""Retrospective CDK2 controls. Only --run starts isolated Scheduler jobs."""
from pathlib import Path
import argparse
from hashlib import sha256
import json
import math

import numpy as np
from rdkit import Chem

import cdk2_panel as panel
import recover
import evaluate

HERE = panel.HERE / 'diagnosis'
ARMS = ('effort', 'shape')


def requests_for_control(arm):
    """Vary only search effort or the source of the starting conformer."""
    if arm not in ARMS:
        raise ValueError('Unknown control')
    jobs = panel.requests_for_panel()
    for job in jobs:
        settings = job['settings']
        if arm == 'effort':
            settings['exhaustiveness'] = 8
        else:
            # Positive control only. Keep bound internal geometry but remove
            # absolute position and apply a proper fixed cyclic rotation.
            mol = Chem.MolFromMolFile(str(panel.DATA/(settings['name']+'-reference.mol')))
            conf = mol.GetConformer()
            xyz = conf.GetPositions()
            for i, p in enumerate((xyz - xyz.mean(axis=0))[:, [1, 2, 0]]):
                conf.SetAtomPosition(i, p)
            settings.update(geometry='keep', ligand=Chem.MolToMolBlock(mol))
    return jobs


def run(root):
    root.mkdir()
    for arm in ARMS:
        print(arm, flush=True)
        recover.execute(root/arm, panel='cdk2-'+arm)
    recover.execute(root/'local', panel='cdk2-local')


def local_controls():
    return [dict(action='local-control', pair=c['id'], receptor=c['receptor'],
                 pdb=(panel.DATA/(c['receptor']+'.pdb')).read_text('ascii'),
                 center=c['settings']['center'], size=c['settings']['size'],
                 starts={'reference': c['reference'], **{
                     str(p['seed']): p['mol'] for p in c['poses'] if p['rank'] == 1}})
            for c in panel.audit(panel.HERE/'results')['cases']]


def angle(x, y):
    """Angle between two directions. Zero means they point the same way."""
    denom = np.linalg.norm(x) * np.linalg.norm(y)
    if denom < 1e-10:
        raise ValueError('Cannot orient a zero-length axis')
    return float(np.degrees(np.arccos(np.clip(np.dot(x, y) / denom, -1., 1.))))


def ligand_fit(x, y):
    """Optimistic diagnostic only. Never used in the recovery criterion."""
    x, y = x - x.mean(0), y - y.mean(0)
    u, _, vt = np.linalg.svd(x.T @ y)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return float(np.sqrt(np.mean(np.sum((x @ u @ vt - y)**2, axis=1))))


def geometry(reference, pose, pdb):
    mol = Chem.MolFromMolBlock(reference)
    query = Chem.MolFromMolBlock(pose)
    # evaluate.measure checks labeled atom identity before this diagnostic.
    aromatic = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
    cyclohexyl = [a.GetIdx() for a in mol.GetAtoms() if a.IsInRing() and not a.GetIsAromatic()]
    polar = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in ('O', 'N')]
    if len(cyclohexyl) != 6 or len(aromatic) not in (6, 9):
        raise ValueError('Unexpected ligand rings')
    def axis(x):
        return x[cyclohexyl].mean(0) - x[aromatic].mean(0)
    x, y = mol.GetConformer().GetPositions(), query.GetConformer().GetPositions()
    maps = mol.GetSubstructMatches(mol, useChirality=True, uniquify=False)
    shape = min(ligand_fit(x, y[list(m)]) for m in maps)
    hinge = set()
    for line in pdb.splitlines():
        if (not line.startswith('ATOM  ') or line[12:16].strip() not in ('N', 'O')
                or int(line[22:26]) not in (81, 83)):
            continue
        pos = [float(line[k:k+8]) for k in (30, 38, 46)]
        if np.linalg.norm(y[polar] - pos, axis=1).min() <= 3.5:
            hinge.add(int(line[22:26]))
    return round(angle(axis(x), axis(y)), 3), round(shape, 5), len(hinge)


def verify_local(control, raw, engine):
    data = json.loads(raw)
    digest = sha256(json.dumps(control, sort_keys=True).encode()).hexdigest()
    if (data['input_sha256'] != digest or
            data['engine'] != {k: engine[k] for k in ('meeko','rdkit','vina_sha256')} or
            set(data['starts']) != set(control['starts'])):
        raise ValueError('Wrong local-control provenance')
    compare = evaluate.comparator(control['starts']['reference'])
    rows = {}
    for key, entry in data['starts'].items():
        if evaluate.comparator(control['starts'][key])(entry['prepared']) > .001:
            raise ValueError('Geometry changed during reference preparation')
        if not all(math.isfinite(entry[k]) for k in ('score_only','local_only')):
            raise ValueError('Nonfinite Vina control score')
        rows[key] = dict(start=key, score_only=entry['score_only'], local_only=entry['local_only'],
                         local_A=round(compare(entry['optimized']), 5))
    return rows


def summaries(arm, request, result, local, engine, detail):
    s = request['settings']
    r, l = request['title'], s['name']
    expected = engine if arm != 'shape' else dict(engine, geometry='keep', conformer_seed=None)
    if ((result['receptor'], result['ligand']) != (r, l) or result['engine'] != expected or
            result['center'] != s['center']):
        raise ValueError('Panel identity or engine mismatch')
    poses, runs = evaluate.measure(result, data=panel.DATA, count=panel.SITES)
    panel.check_clashes(request['pdb'], result['poses'])
    ref, _ = evaluate.reference(r, l, panel.DATA, panel.SITES)
    if geometry(ref, ref, request['pdb'])[2] != 2:
        raise ValueError('Expected both hinge contacts on each reference')
    for run in runs:
        seed = run['seed']
        candidates = [p for p in poses if p['seed'] == seed]
        first = candidates[0]
        best = min(candidates, key=lambda p:p['symmetry_A'])
        mols = {p['rank']: p['mol'] for p in result['poses'] if p['seed'] == seed}
        pose_geometry = {}
        for p in candidates:
            rank = p['rank']
            theta, shape, hinge = geometry(ref, mols[rank], request['pdb'])
            pose_geometry[rank] = (theta, shape, hinge)
            detail.append(dict(arm=arm, **p, axis_angle_deg=theta, fitted_shape_A=shape,
                               hinge_residue_count=hinge))
        theta, shape, hinge = pose_geometry[1]
        best_angle, _, best_hinge = pose_geometry[best['rank']]
        yield dict(receptor=r, ligand=l, seed=seed, arm=arm, poses=run['modes'],
                   rank1Angle=theta, rank1Shape=shape, rank1_A=run['rank1_A'], hinge=hinge,
                   best_A=run['best_any_A'], bestRank=best['rank'], bestMol=mols[best['rank']],
                   bestAngle=best_angle, bestHinge=best_hinge,
                   firstHit=next((p['rank'] for p in candidates if p['recovered']), None),
                   rank1_score=first['vina_kcal_mol'], best_score=best['vina_kcal_mol'],
                   referenceLocal_A=local['reference']['local_A'],
                   referenceLocalScore=local['reference']['local_only'],
                   rank1LocalScore=local[str(seed)]['local_only'])


def audit(root, *, check=True):
    controls = {c['pair']:c for c in local_controls()}
    digest, local, diagnostics, detail = {}, {}, [], []
    def read(path, name):
        raw = path.read_bytes()
        digest[name] = sha256(raw).hexdigest()
        return raw
    engine = json.loads((panel.HERE/'results/1E1V-1E1V.json').read_bytes())['engine']
    for name, control in controls.items():
        raw = read(root/'local'/(name+'.json'), 'local/'+name+'.json')
        rows = verify_local(control, raw, engine)
        local[name] = rows
    for arm in ('baseline', *ARMS):
        baseline = arm == 'baseline'
        folder = panel.HERE/'results' if baseline else root/arm
        requests = panel.requests_for_panel() if baseline else requests_for_control(arm)
        digest[arm+'-requests'] = sha256(panel.serialize(requests)).hexdigest()
        for job in requests:
            name = job['title']+'-'+job['settings']['name']
            raw = read(folder/(name+'.json'), arm+'/'+name+'.json')
            diagnostics.extend(summaries(arm, job, json.loads(raw), local[name], engine, detail))
    records = [{k:v for k, v in row.items() if k != 'bestMol'} for row in diagnostics]
    files = {'diagnostics.json': panel.serialize(diagnostics), 'searches.csv':evaluate.table(records),
             'poses.csv': evaluate.table(detail),
             'local.csv': evaluate.table([dict(pair=name, **row) for name, rows in local.items()
                                         for row in rows.values()]),
             'digests.json': (json.dumps(digest, sort_keys=True, indent=2)+'\n').encode()}
    for name, raw in files.items():
        if check:
            if raw != (root/name).read_bytes():
                raise ValueError('Changed diagnosis or measurements in '+name)
        else:
            with (root/name).open('xb') as stream:
                stream.write(raw)
    return diagnostics


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--run', type=Path)
    args = cli.parse_args()
    if args.run:
        run(args.run.resolve())
    rows = audit(args.run or HERE, check=not args.run)
    for arm in ('baseline', *ARMS):
        group = [s for s in rows if s['arm'] == arm]
        print(arm, 'searches', len(group), 'poses', sum(s['poses'] for s in group),
              'recovered within 2 A at rank 1, top five, any rank',
              *(sum((s['firstHit'] or 1000) <= n for s in group) for n in [1, 5, 9]))

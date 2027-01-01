"""Inspect locked results after evaluation. Never imported by the prediction worker."""
from pathlib import Path
import itertools
import json
import sys

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import studio_context_study as study
from studio_recovery import require, pairs, superpose, rms


def bootstrap(differences):
    # All ordered resamples of five independent protein units. Never resample seeds.
    draws = [np.mean(d) for d in itertools.product(differences, repeat=len(differences))]
    return dict(mean=round(float(np.mean(differences)), 4),
                interval=np.percentile(draws, [2.5, 97.5]).round(4).tolist())


def transferred(src, answer):
    a, b = pairs(src['pdb'], answer['pdb'], 'A')
    fit = superpose(b, a)
    truth = fit(np.array([answer['ligand'][n] for n in sorted(src['ligand'])]))
    result = dict(globalFit=round(rms(a, fit(b)), 4))
    mol = Chem.MolFromMolBlock(src['mol'])
    for key in ['pdb', 'altPdb']:
        pdb = src[key]
        center = study.model.center(src, key == 'altPdb')
        radius = np.abs(truth - center).max()
        check = study.model.quality_check(pdb, mol)(truth)
        # Evaluate only the transferred ligand vs actual protein heavy atoms.
        # Differences in experimental ligand bond lengths are not clashes.
        xyz = np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in pdb.splitlines()])
        hits = np.linalg.norm(xyz[:, None]-truth, axis=2).min(1) <= 5
        contacts = sorted({l[17:27].strip() for l, yes in zip(pdb.splitlines(), hits) if yes})
        result[key] = dict(maxBoxOffset=round(float(radius), 4), clashes=check['clashes'],
                           chains=check['chains'], contacts=contacts)
    return result


def diagnose():
    p = study.protocol()
    inputs, refs = study.material(p), study.material(p, True)
    results = study.verify(json.loads((HERE/'results.json').read_bytes()))
    checked = study.evaluate(p, inputs, HERE/'predictions', results['trialHash'])
    require(results == checked, 'Bundled report differs from its locked pose files.')
    stats = {}
    changes = []
    controls = {}
    counts = dict(poses=0, failed=0, clashes=0, internal=0, inversions=0, rejected=0)
    for c in results['rows']:
        code = c['code']
        controls[code] = transferred(inputs[code], refs[code])
        metrics = {}
        for t in c['attempts']:
            by_key = {}
            for search in t['searches'].values():
                counts['failed'] += bool(search['failure'])
                for x in search['poses']:
                    by_key[x['key']] = x
                    counts['poses'] += 1
                    counts['rejected'] += not x['valid']
                    for k in ('clashes','internal','inversions'):
                        counts[k] += x[k] > 0
            for pool, methods in t['orders'].items():
                for k, keys in methods.items():
                    poses = [by_key[x] for x in keys]
                    first = poses[0]
                    values = metrics.setdefault(pool+'_'+k, [])
                    values.append(dict(rmsd=first['symmetry'], hit=first['symmetry'] <= 2,
                                       top5=any(x['symmetry'] <= 2 for x in poses[:5]),
                                       sampled=any(x['symmetry'] <= 2 for x in poses),
                                       either=first['either'] <= 2, valid=first['valid'],
                                       clash=first['clashes'] > 0))
        for name, values in metrics.items():
            stats.setdefault(name, {})[code] = {k:float(np.mean([v[k] for v in values])) for k in values[0]}
    for a, b in [('apo_vina','mixed_vina'), ('apo_consensus','mixed_consensus'),
                 ('apo_vina','apo_consensus'), ('mixed_vina','mixed_consensus'),
                 ('apo_vina','mixed_consensus')]:
        changes.append(dict(start=a, end=b, **{
            k:bootstrap([stats[b][code][k]-stats[a][code][k] for code in controls])
            for k in ('rmsd','top5','sampled')}))
    return dict(counts=counts, transferred=controls, paired=changes, averagesByProtein=stats)


if __name__ == '__main__':
    print(json.dumps(diagnose(), indent=2, sort_keys=True, allow_nan=False))

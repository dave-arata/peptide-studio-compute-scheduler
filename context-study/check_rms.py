"""Recompute paired study errors using SciPy and RDKit without fitting a ligand.

Run python check_rms.py COMPLETED_JOB_DIRECTORY with predictions and context.json present.
For a separate score file, pass its path as a second argument.
"""
from pathlib import Path
import gzip
import json
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import studio_context_study as study
from studio_recovery import require, sha


def write_xyz(mol, coords):
    xyz = np.asarray(coords, dtype=float)
    require(xyz.shape == (mol.GetNumAtoms(), 3) and np.isfinite(xyz).all())
    conf = mol.GetConformer()
    for i, point in enumerate(xyz):
        conf.SetAtomPosition(i, point)


def targets(source, reference):
    # Share the protocol's residue correspondence, but use an independent proper rotation.
    fixed, mobile = study.old.pairs(source['pdb'], reference['pdb'], 'A')
    x, y = fixed.mean(0), mobile.mean(0)
    rot = Rotation.align_vectors(fixed-x, mobile-y)[0]
    ligand = Chem.MolFromMolBlock(source['mol'])
    copies = []
    for field in ('ligand', 'alternateLigand'):
        if field not in reference:
            continue
        require(set(source['ligand']) == set(reference[field]))
        coords = np.array([reference[field][name] for name in sorted(source['ligand'])])
        target = Chem.Mol(ligand)
        write_xyz(target, rot.apply(coords-y)+x)
        copies.append(target)
    return ligand, copies


def distances(moving, copies):
    ordered = [[(i, i) for i in range(moving.GetNumAtoms())]]
    named = rdMolAlign.CalcRMS(moving, copies[0], map=ordered, symmetrizeConjugatedTerminalGroups=False)
    sym = [rdMolAlign.CalcRMS(moving, ref, symmetrizeConjugatedTerminalGroups=False)
           for ref in copies]
    return dict(named=named, symmetry=sym[0], either=min(sym))


def check(folder, report_path=None):
    protocol = study.protocol()
    inputs, answers = study.material(protocol), study.material(protocol, True)
    report = study.verify(json.loads((report_path or folder/'context.json').read_bytes()))
    raw = (folder/'predictions.json').read_bytes()
    require(sha(raw) == report['trialHash'], 'Prediction manifest changed.')
    digests = json.loads(raw)['files']
    total = alternate = 0
    errors = dict(named=0., symmetry=0., either=0.)
    consumed = set()
    for row in report['rows']:
        code = row['code']
        moving, copies = targets(inputs[code], answers[code])
        for attempt in row['attempts']:
            name = f"{code}-{attempt['seed']}.json.gz"
            raw = gzip.decompress((folder/name).read_bytes())
            require(name not in consumed and sha(raw) == digests[name], 'Invalid trial ' + name)
            consumed.add(name)
            searches = json.loads(raw)['searches']
            require(set(searches) == set(attempt['searches']))
            for label, result in attempt['searches'].items():
                poses = searches[label]['poses']
                for original, measured in zip(poses, result['poses'], strict=True):
                    require(original['key'] == measured['key'])
                    write_xyz(moving, original['xyz'])
                    for key, value in distances(moving, copies).items():
                        diff = abs(value-measured[key])
                        require(diff < 5.1e-9, f'RDKit disagreement in {name} {label} {key}')
                        errors[key] = max(errors[key], diff)
                    total += 1
                    alternate += int(len(copies) > 1)
    require(total > 0 and consumed == set(digests))
    return dict(poses=total, measurements=3*total, alternatePoses=alternate,
                maxDifference=max(errors.values()), byField=errors)


if __name__ == '__main__':
    print(json.dumps(check(*map(Path, sys.argv[1:]))))

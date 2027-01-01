"""Verify the reported ligand RMSDs with SciPy and RDKit, without fitting ligands.

Pass the prediction folder and, optionally, a separate report JSON file.
"""
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from studio_recovery import require, sha, pairs


def write_xyz(mol, coords):
    xyz=np.asarray(coords,dtype=float)
    require(xyz.shape==(mol.GetNumAtoms(),3) and np.isfinite(xyz).all())
    conf=mol.GetConformer()
    for i,point in enumerate(xyz):
        conf.SetAtomPosition(i,point)


def targets(source, reference):
    # Reuse amino-acid correspondence, compute separate proper rotations with SciPy.
    # The anchor numbers refer to the input, never the answer (e.g., 1VFL vs 1NDW).
    fixed,mobile=pairs(source['pdb'],reference['pdb'],'A')
    anchors={tuple(float(l[i:i+8]) for i in (30,38,46)) for l in source['pdb'].splitlines()
             if l[21]=='A' and l[12:16].strip()=='CA' and int(l[22:26]) in source['anchors']}
    site=np.array([tuple(x) in anchors for x in fixed])
    require(site.sum()>=3,'Too few matched anchors.')
    ligand=Chem.MolFromMolBlock(source['mol'])
    require(set(source['ligand'])==set(reference['ligand']))
    coords=np.array([reference['ligand'][name] for name in sorted(source['ligand'])])
    copies=[]
    for a,b in [(fixed,mobile),(fixed[site],mobile[site])]:
        x,y=a.mean(0),b.mean(0)
        require(np.linalg.matrix_rank(a-x)>=2 and np.linalg.matrix_rank(b-y)>=2)
        rot=Rotation.align_vectors(a-x,b-y)[0]
        target=Chem.Mol(ligand)
        write_xyz(target,rot.apply(coords-y)+x)
        copies.append(target)
    return ligand,copies


def distances(moving, copies):
    # Use the original supplied ligand graph for every state. Do not merge terminal
    # conjugated groups when the original graph distinguishes their bond orders.
    ordered=[[(i,i) for i in range(moving.GetNumAtoms())]]
    named=rdMolAlign.CalcRMS(moving,copies[0],map=ordered,symmetrizeConjugatedTerminalGroups=False)
    symmetry,local=[rdMolAlign.CalcRMS(moving,ref,symmetrizeConjugatedTerminalGroups=False)
                    for ref in copies]
    return dict(named=named,symmetry=symmetry,local=local)


def check(folder, report_path=None):
    import studio_state_study as study
    report=study.verify(json.loads((report_path or folder/'state.json').read_bytes()))
    raw=(folder/'predictions.json').read_bytes()
    require(sha(raw)==report['trialHash'],'Prediction manifest changed.')
    digests=json.loads(raw)['files']
    jobs={}
    for row in report['rows']:
        for attempt in row['attempts']:
            key=(row['code'],attempt['seed'])
            name=f"{key[0]}-{key[1]}.json.gz"
            raw=gzip.decompress((folder/name).read_bytes())
            require(key not in jobs and sha(raw)==digests[name],'Invalid trial '+name)
            jobs[key]=json.loads(raw)
    require(len(jobs)==len(digests),'Incomplete set of trials.')
    protocol=study.protocol()
    inputs,answers=study.material(protocol),study.material(protocol,True)
    errors=dict(named=0.,symmetry=0.,local=0.)
    total=0
    for row in report['rows']:
        code=row['code']
        moving,copies=targets(inputs[code],answers[code])
        for attempt in row['attempts']:
            key=(code,attempt['seed'])
            searches=jobs[key]['searches']
            require(set(searches)==set(attempt['searches']))
            for label,result in attempt['searches'].items():
                poses=searches[label]['poses']
                for original,measured in zip(poses,result['poses'],strict=True):
                    require(original['key']==measured['key'])
                    write_xyz(moving,original['xyz'])
                    for field,value in distances(moving,copies).items():
                        diff=abs(value-measured[field])
                        require(diff<5.1e-9,f'RDKit disagreement in {key} {label} {field}')
                        errors[field]=max(errors[field],diff)
                    total+=1
    require(total>0)
    return dict(poses=total,measurements=3*total,maxDifference=max(errors.values()),byField=errors)


if __name__=='__main__':
    print(json.dumps(check(*map(Path,sys.argv[1:]))))

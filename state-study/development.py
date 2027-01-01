"""Retrospective geometry controls on the five *previous* receptor study cases.

No docking, no state selection for the new panel and no search on the new panel.
"""
import json
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem, rdBase
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import studio_context_study as old
from studio_geometry_study import aligned_rms, symmetry
from studio_microstates import enumerate_states, VERSION
from studio_recovery import require, pairs, superpose


def atom_table(pdb):
    table={}
    for line in pdb.splitlines():
        key=(line[21:27],line[17:20],line[12:16].strip())
        require(key not in table)
        table[key]=np.array([float(line[i:i+8]) for i in (30,38,46)])
    return table


def frame(table,key):
    ca=table[key+('CA',)]
    x=table[key+('C',)]-ca
    x=x/np.linalg.norm(x)
    z=np.cross(x,table[key+('N',)]-ca)
    z=z/np.linalg.norm(z)
    return ca,np.stack([x,np.cross(z,x),z])


def receptor_comparison(src,mol,truth):
    first,second=atom_table(src['pdb']),atom_table(src['altPdb'])
    same=set(first).intersection(second)
    frames={k[:2] for k in same if all(k[:2]+(n,) in same for n in ('N','CA','C'))}
    common=sorted(k for k in same if k[:2] in frames)
    require(common)
    pt=Chem.GetPeriodicTable()
    ligand_radii=np.array([pt.GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    protein_radii=np.array([pt.GetRvdw(k[2][0]) for k in common])
    coord=[np.array([t[k] for k in common]) for t in (first,second)]
    selected={k[:2] for k in common if k[2] not in ('N','CA','C','O','OXT') and
              min(np.linalg.norm(t[k]-truth,axis=1).min() for t in (first,second))<=8}
    def measure(back,side):
        x=coord[back].copy()
        if back!=side:
            for i,k in enumerate(common):
                if k[:2] not in selected or k[2] in ('N','CA','C','O','OXT'):
                    continue
                dst,b=frame((first,second)[back],k[:2])
                src,a=frame((first,second)[side],k[:2])
                x[i]=dst+(coord[side][i]-src)@a.T@b
        distances=np.linalg.norm(x[:,None]-truth,axis=-1)
        overlap=distances<.75*(protein_radii[:,None]+ligand_radii)
        touching=sorted({common[i][0].strip() for i in np.nonzero(overlap)[0]})
        # A local side-chain transplant can collide with the other receptor atoms.
        close=[(i,j) for i,j in cKDTree(x).query_pairs(1.5)
               if common[i][:2]!=common[j][:2] and {common[i][2],common[j][2]}!={'C','N'}]
        return dict(clashes=int(overlap.sum()),residues=touching,closest=round(float(distances.min()),4),
                    shortProteinPairs=len(close))
    return dict(commonAtoms=len(common),omittedAtoms=[len(t)-len(common) for t in (first,second)],
                nearbySideChains=len(selected),original=measure(0,0),changedSide=measure(0,1),
                changedBackbone=measure(1,0),alternative=measure(1,1))


def conformer_controls(src,mol,truth,seed):
    maps=symmetry(mol)
    rows=[]
    states=enumerate_states(mol,seed=seed,limit=6,conformers=3)
    for x in states:
        item={k:x[k] for k in ('state','conformer','kind','charge','smiles','ringRms','shapeRms','delta','atomMap')}
        require(item['atomMap']==list(range(1,len(src['ligand'])+1)))
        xyz=Chem.MolFromMolBlock(x['mol']).GetConformer().GetPositions()
        item['fit']=round(aligned_rms(xyz,truth,maps),5)
        rows.append(item)
    # Use only the first conformer per chemical state for these state-family checks.
    initial=rows[0]['fit']
    require(rows[0]['state']==1 and rows[0]['conformer']==1)
    def best(group):
        return min((x['fit'] for x in rows if group(x)),default=None)
    return dict(seed=seed,initial=initial,
        inputBest=best(lambda x:x['kind']=='input'),
        ringAlternative=best(lambda x:x['kind']=='input' and x['ringRms']>=.20),
        protonation=best(lambda x:x['kind']=='protonation' and x['conformer']==1),
        tautomer=best(lambda x:x['kind']=='tautomer' and x['conformer']==1),
        allBest=best(lambda x:True),shapes=rows)


def controls():
    panel=old.protocol()
    inputs=old.material(panel)
    answers=old.material(panel,True)
    rows=[]
    for case in panel['cases']:
        code=case['code']
        src,answer=inputs[code],answers[code]
        mol=Chem.MolFromMolBlock(src['mol'])
        a,b=pairs(src['pdb'],answer['pdb'],'A')
        truth=superpose(b,a)(np.array([answer['ligand'][name] for name in sorted(src['ligand'])]))
        rows.append(dict(code=code,title=case['title'],receptor=receptor_comparison(src,mol,truth),
                         attempts=[conformer_controls(src,mol,truth,seed) for seed in panel['seeds']]))
    return dict(panel=old.PANEL,method=VERSION,rdkit=rdBase.rdkitVersion,rows=rows)


if __name__=='__main__':
    print(json.dumps(controls(),indent=2,allow_nan=False))

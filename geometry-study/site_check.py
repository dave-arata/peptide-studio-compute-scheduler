"""Post-scoring analysis, never imported by prediction. Print JSON on stdout."""
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.distance import cdist

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import studio_geometry_study as study
from studio_ligand_audit import geometry


def make_checks():
    p=study.protocol()
    inputs=study.material(p)
    references=study.material(p,True)
    checks={}
    for c in p['cases']:
        code=c['code']
        source,ref=inputs[code],references[code]
        a,b=study.old.pairs(source['pdb'],ref['pdb'],'A')
        align=study.old.superpose(b,a)
        truth=align(np.asarray([ref['ligand'][k] for k in sorted(source['ligand'])]))
        receptor,center,*_=geometry(source)
        lines=source['pdb'].splitlines()
        ca=cdist(a,truth).min(1)<7
        distances=cdist(receptor,truth)
        adjacent=np.where(distances.min(1)<2.2)[0]
        residues=sorted({lines[j][17:20]+' '+lines[j][22:27].strip() for j in adjacent})
        checks[code]=dict(clashes=int((distances<2.2).sum()),closest=round(float(distances.min()),3),
            extent=round(float(abs(truth-center).max()),3),residues=residues,
            caRmsd=round(study.old.rms(a[ca],align(b)[ca]),3))
    return dict(panel=study.PANEL,checks=checks)


if __name__=='__main__':
    print(study.encode(make_checks()).decode('ascii'))

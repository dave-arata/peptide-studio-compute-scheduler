"""Compare all published pose distances with RDKit CalcRMS, with no ligand fitting."""
from pathlib import Path
import gzip
import json
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import studio_geometry_study as study


def check(folder):
    p=study.protocol()
    inputs=study.material(p)
    targets=study.material(p,True)
    report=study.verify(json.loads((folder/'geometry.json').read_bytes()))
    raw=(folder/'predictions.json').read_bytes()
    study.require(study.sha(raw)==report['trialHash'])
    digests=json.loads(raw)['files']
    maximum=0.
    total=0
    for case in report['rows']:
        code=case['code']
        source=inputs[code]
        truth=targets[code]
        a,b=study.old.pairs(source['pdb'],truth['pdb'],'A')
        coords=study.old.superpose(b,a)(np.array([truth['ligand'][i] for i in sorted(source['ligand'])]))
        fixed=Chem.MolFromMolBlock(source['mol'])
        moving=Chem.Mol(fixed)
        for i,xyz in enumerate(coords):
            fixed.GetConformer().SetAtomPosition(i,xyz)
        ordered=[[(i,i) for i in range(fixed.GetNumAtoms())]]
        for attempt in case['attempts']:
            name=code+'-'+str(attempt['seed'])+'.json.gz'
            data=gzip.decompress((folder/name).read_bytes())
            study.require(study.sha(data)==digests[name])
            arms=json.loads(data)['arms']
            for method,result in attempt['arms'].items():
                for original,measured in zip(arms[method]['poses'],result['poses'],strict=True):
                    for i,xyz in enumerate(original['xyz']):
                        moving.GetConformer().SetAtomPosition(i,xyz)
                    for key,mapping in [('named',ordered),('symmetry',None)]:
                        actual=rdMolAlign.CalcRMS(moving,fixed,map=mapping,symmetrizeConjugatedTerminalGroups=False)
                        diff=abs(actual-measured[key])
                        study.require(diff<1e-5,'RDKit disagreement in '+code+' '+method+' '+key)
                        maximum=max(maximum,diff)
                    total+=1
    study.require(total>0)
    return dict(poses=total,measurements=2*total,maxDifference=maximum)


if __name__=='__main__':
    print(json.dumps(check(Path(sys.argv[1]))))

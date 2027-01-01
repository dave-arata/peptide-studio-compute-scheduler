"""Build overlay data from a verified study. Fits the receptor only."""
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import studio_context_study as study
from studio_recovery import require, pairs, superpose, sha, encode


def make():
    p = study.protocol()
    inputs, refs = study.material(p), study.material(p, True)
    r = study.verify(json.loads((HERE/'results.json').read_bytes()))
    require(r == study.evaluate(p, inputs, HERE/'predictions', r['trialHash']))
    coords = {}
    for row in r['rows']:
        code = row['code']
        src, dst = inputs[code], refs[code]
        names = sorted(src['ligand'])
        a, b = pairs(src['pdb'], dst['pdb'], 'A')
        truth = superpose(b, a)(np.array([dst['ligand'][k] for k in names]))
        mol = Chem.MolFromMolBlock(src['mol'])
        poses = {}
        for t in row['attempts']:
            filename = f"{code}-{t['seed']}.json.gz"
            entry = json.loads(gzip.decompress((HERE/'predictions'/filename).read_bytes()))
            poses[str(t['seed'])] = {pose['key']:pose['xyz'] for run in entry['searches'].values() for pose in run['poses']}
        coords[code] = dict(pdb=src['pdb'], alt=src['altPdb'], names=names,
                            truth=truth.round(6).tolist(), poses=poses,
                            elements=[a.GetSymbol() for a in mol.GetAtoms()],
                            bonds=[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in mol.GetBonds()])
    return encode(dict(trialHash=r['trialHash'],coords=coords))


if __name__ == '__main__':
    raw = make()
    Path(sys.argv[1]).write_bytes(raw+b'\n')
    print('Coordinate digest', sha(raw))

"""Audit the two input receptors without reading a bound answer.

Run python audit_inputs.py RCSB_DIRECTORY. Requires NumPy.
"""
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import hashlib
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RADIUS = 8.0
# Standard non-hydrogen atoms per amino acid. Terminal OXT is optional.
COUNTS = dict(ALA=5, ARG=11, ASN=8, ASP=8, CYS=6, GLN=9, GLU=9, GLY=4, HIS=10, ILE=8,
              LEU=8, LYS=9, MET=8, PHE=11, PRO=7, SER=6, THR=7, TRP=14, TYR=12, VAL=7)


def xyz(line):
    return np.array([float(line[i:i+8]) for i in (30, 38, 46)])


def source(base, name, hashes):
    raw = (base/name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != hashes[name]:
        raise ValueError(f'Source changed: {name}')
    return raw.decode('ascii').splitlines()


def model_data(rows, chains, markers):
    points = [xyz(r) for r in rows if r[21] in chains and int(r[22:26]) in markers
              and r[12:16].strip() == 'CA']
    assert len(points) == len(chains)*len(markers)
    center = np.mean(points, axis=0)
    by_res = defaultdict(list)
    for r in rows:
        by_res[r[17:27]].append(r)
    incomplete = []
    gaps = []
    near_chains = set()
    by_chain = defaultdict(set)
    for resid, lines in by_res.items():
        chain = resid[4]
        number = int(resid[5:9])
        by_chain[chain].add(number)
        if min(np.linalg.norm(xyz(r)-center) for r in lines) > RADIUS:
            continue
        near_chains.add(chain)
        available = {r[12:16].strip() for r in lines} - {'OXT'}
        if len(available) < COUNTS[resid[:3]]:
            incomplete.append(f'{chain} {resid[:3]}{number}')
    for chain, numbers in by_chain.items():
        missing = sorted(set(range(min(numbers), max(numbers)+1)) - numbers)
        if missing:
            gaps.append((chain, missing))
    return center, sorted(near_chains), incomplete, gaps


def omissions(raw, chains, markers):
    # Count ordered nonprotein residues in the original coordinate frame.
    # The second copy of the transthyretin dimer uses the assembly 1 operator.
    m = [r for r in raw if r.startswith('ATOM  ') and r[21] == 'A'
         and r[12:16].strip() == 'CA' and r[16] in ' A' and float(r[54:60]) > 0
         and int(r[22:26]) in markers]
    centers = [xyz(r) for r in m]
    operators = [(np.eye(3), np.zeros(3))]
    selected = 'A'
    if 'C' in chains:
        mat = np.array([list(map(float, r.split()[4:])) for r in raw
                        if r.startswith('REMARK 350   BIOMT') and r.split()[3] == '2'])
        operators.append((mat[:, :3], mat[:, 3]))
        centers += [mat[:, :3] @ xyz(r)+mat[:, 3] for r in m]
        selected = 'AB'
    assert len(centers) == len(chains)*len(markers)
    center = np.mean(centers, axis=0)
    het = set()
    excluded = set()
    for r in raw:
        if not r.startswith(('ATOM  ', 'HETATM')) or r[76:78].strip() in ('H', 'D') or float(r[54:60]) <= 0:
            continue
        if r[21] not in selected:
            if r.startswith('ATOM  ') and np.linalg.norm(xyz(r)-center) <= RADIUS:
                excluded.add(r[21])
            continue
        if r.startswith('HETATM'):
            for i, (rot, shift) in enumerate(operators):
                if np.linalg.norm(rot @ xyz(r)+shift-center) <= RADIUS:
                    het.add((i, r[17:27]))
    return dict(sorted(Counter(x[:3].strip() for _, x in het).items())), sorted(excluded)


def main(base):
    panel = json.loads((HERE/'panel.json').read_bytes())
    raw = gzip.decompress((HERE/'inputs.json.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest() == panel['inputs']
    data = json.loads(raw)
    for case in panel['cases']:
        entry = data[case['code']]
        for field, code in zip(('pdb', 'altPdb'), case['inputs'][::2]):
            raw = source(base, code+'.pdb', panel['sources'])
            markers = entry['anchors' if field == 'pdb' else 'altAnchors']
            chains = entry['anchorChains']
            rows = entry[field].splitlines()
            center, near, incomplete, gaps = model_data(rows, chains, markers)
            omitted, excluded = omissions(raw, chains, markers)
            print(code, 'atoms', len(rows), 'center', center.round(3), 'nearby', near,
                  'incomplete', incomplete, 'omitted', omitted, 'excluded chains', excluded, 'gaps', gaps)


if __name__ == '__main__':
    main(Path(sys.argv[1]))

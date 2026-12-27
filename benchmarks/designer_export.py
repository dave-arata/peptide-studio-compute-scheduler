"""Rebuild the offline Designer view from the verified BRD4 measurements.

Run with the Scheduler docking Python, e.g.
python benchmarks/designer_export.py ../designer/examples/pose-recovery.json
Use --check to compare the file without rewriting it. No search is launched.
"""
import argparse
from itertools import product
import json
from pathlib import Path

from evaluate import CUTOFF, TOP_N, evaluate, load_pair, measure, paired, reference
from recover import DATA, FLEX_ID, FLEX_SITE, HERE, IDS, SETTINGS
from studio_ligand import clash_counter


def bundle():
    folder = HERE / 'results'
    evaluate(folder, check=True)
    inputs = {}
    for code in IDS:
        mol = (DATA / (code + '-input.mol')).read_text(encoding='ascii')
        inputs[code] = dict(pdb=(DATA / (code + '.pdb')).read_text(encoding='ascii'),
                            input=mol, name=mol.splitlines()[0].strip())
    cases = []
    for r, l in product(IDS, repeat=2):
        for flexible in ([False, True] if r == l == FLEX_ID else [False]):
            raw = (json.loads((folder / 'paired.json').read_bytes()) if flexible
                   else load_pair(folder, r, l))
            ref, ca_error = reference(r, l)
            rows, searches = measure(raw)
            poses = {(p['seed'], p['rank']): p for p in raw['poses']}
            count = clash_counter(inputs[r]['pdb'], [FLEX_SITE] if flexible else [])
            for row in rows:
                pose = poses[row['seed'], row['rank']]
                row['mol'] = pose['mol']
                row['clashPairs'] = count(pose['mol'], pose.get('flex', []))
                if flexible:
                    row['flex'] = pose['flex']
            cases.append(dict(id=f'{r}-{l}' + ('-flex' if flexible else ''),
                              method='flex' if flexible else rows[0]['test'],
                              receptor=r, ligand=l, reference=ref, caFit=round(ca_error, 5),
                              settings=dict(SETTINGS, center=raw['center'],
                                            flex=[FLEX_SITE] if flexible else []),
                              poses=rows, searches=searches))
    return dict(version=1, inputs=inputs, cases=cases, threshold=CUTOFF, top=TOP_N,
                paired=paired(folder))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    data = (json.dumps(bundle(), sort_keys=True, ensure_ascii=True, separators=(',', ':'),
                       allow_nan=False) + '\n').encode('ascii')
    if args.check:
        if args.output.read_bytes() != data:
            raise SystemExit('Designer fixture differs from the verified measurements.')
    else:
        args.output.write_bytes(data)
    print('Verified', len(data), 'bytes for Designer.')

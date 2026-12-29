"""Compare one preselected Boltz-2 CCD prediction with the frozen Vina pools.

Run in the docking environment from the Scheduler repository:
    python state-study/check_cofold.py 6JVF_VHS path/to/model.cif

Provide the public pilot's observed sequence as chain A and the CCD ligand as B.
This is a retrospective diagnostic. Select the model before seeing the results.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import studio_geometry_study as geometry
import studio_state_study as study
from studio_recovery import require, rms, sha, superpose

MANIFEST = '3ac3970c56163348051dc5af87dcbaf1a6185b37b6912fcb052f5563c51eb026'


def coordinates(raw, src, ccd, mol):
    """Use only unambiguous label identifiers. Never fit the ligand itself."""
    trace = [line for line in src['pdb'].splitlines() if line[12:16].strip() == 'CA']
    target = np.array([[float(line[i:i+8]) for i in (30, 38, 46)] for line in trace])
    names = sorted(src['ligand'])
    require(len(names) == mol.GetNumAtoms())
    elements = dict(zip(names, (a.GetSymbol().upper() for a in mol.GetAtoms())))
    require(0 < len(raw) <= 8_000_000 and b'\0' not in raw, 'Expected a single small mmCIF file.')
    doc = gemmi.cif.read_string(raw.decode('utf8'))
    require(len(doc) == 1, 'Supply one mmCIF block.')
    table = doc.sole_block().find_mmcif_category('_atom_site.')
    cols = [tag.split('.')[-1].lower() for tag in table.tags]
    required = {'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_seq_id',
                'type_symbol', 'cartn_x', 'cartn_y', 'cartn_z'}
    require(required.issubset(cols) and 0 < len(table) <= 20_000, 'Invalid mmCIF atom table.')
    ca, ligand, models, groups, seen = {}, {}, set(), set(), set()
    for row in table:
        atom = dict(zip(cols, map(gemmi.cif.as_string, row)))
        chain, component = atom['label_asym_id'], atom['label_comp_id']
        pos, name = atom['label_seq_id'], atom['label_atom_id']
        element = atom['type_symbol'].upper()
        models.add(atom.get('pdbx_pdb_model_num', '1'))
        require(len(models) == 1 and not atom.get('label_alt_id') and not atom.get('pdbx_pdb_ins_code'),
                'Select one model without insertion codes or alternate locations.')
        require(chain in ('A', 'B'), 'Expected only protein A and ligand B.')
        key = (chain, pos, name)
        require(name and key not in seen, 'Duplicate or missing atom name.')
        seen.add(key)
        point = np.array([float(atom['cartn_' + axis]) for axis in 'xyz'])
        require(np.isfinite(point).all() and np.abs(point).max() < 1e5, 'Invalid Cartesian coordinate.')
        if chain == 'A':
            require(pos.isdigit() and 1 <= int(pos) <= len(trace) and pos == str(int(pos))
                    and component == trace[int(pos)-1][17:20], 'Chain A must match the exported sequence.')
            if name == 'CA':
                require(element == 'C', 'Invalid alpha carbon.')
                ca[int(pos)] = point
        else:
            groups.add((pos, atom.get('auth_seq_id'), atom.get('auth_asym_id')))
            require(len(groups) == 1 and component == ccd, 'Expected one CCD ligand ' + ccd + ' on chain B.')
            if element not in ('H', 'D'):
                require(elements.get(name) == element, 'Expected exact CCD atom names and elements.')
                ligand[name] = point
        if (chain == 'A' and name == 'CA') or (chain == 'B' and element not in ('H', 'D')):
            require(float(atom.get('occupancy', '1')) == 1, 'Ambiguous occupancy.')
    require(len(ca) == len(trace) and set(ligand) == set(names), 'Missing alpha carbon or ligand atom.')
    mobile = np.array([ca[k] for k in sorted(ca)])
    require(np.linalg.matrix_rank(mobile - mobile.mean(0)) == 3, 'Degenerate protein alignment.')
    transform = superpose(mobile, target)
    placed = transform(np.array([ligand[k] for k in names]))
    return placed, rms(transform(mobile), target), len(trace)


def available(code, protocol):
    """Read only the sealed predictions. No experimental answers or outcome tables."""
    folder = study.STUDY/'predictions'
    raw = (folder/'predictions.json').read_bytes()
    require(sha(raw) == MANIFEST, 'Expected the frozen 0.33 prediction archive.')
    files = json.loads(raw)['files']
    for seed in protocol['seeds']:
        name = f'{code}-{seed}.json.gz'
        trial = gzip.decompress((folder/name).read_bytes())
        require(sha(trial) == files[name], 'Prediction file changed.')
        data = json.loads(trial)
        poses = {p['key']: p['xyz'] for run in ('primary', 'repeat') for p in data['searches'][run]['poses']}
        yield seed, {key: poses[key] for key in data['orders']['baseline']}


def compare(code, raw):
    protocol = study.protocol()
    matches = [c for c in protocol['cases'] if code in (c['code'], '_'.join(c['inputs'][:2]))]
    require(len(matches) == 1, 'Choose a frozen pilot target.')
    case = matches[0]
    code = case['code']
    source, ccd, _ = case['inputs']
    src = study.material(protocol)[code]
    mol = Chem.MolFromMolBlock(src['mol'])
    maps = geometry.symmetry(mol)
    xyz, fit, count = coordinates(raw, src, ccd, mol)

    def distance(a, b):
        return geometry.deviations(a, b, maps)[1]

    selected = []
    for seed, poses in available(code, protocol):
        require(poses, 'No baseline poses for this seed.')
        # Stable sort breaks exact ties by the original Vina order.
        by_agreement = sorted(poses, key=lambda k: distance(poses[k], xyz))
        selected.append((seed, poses, by_agreement))

    # Lock all choices before opening bound coordinates. Report answers separately.
    answer = study.material(protocol, True)[code]
    reference = study.reference_frames(src, answer)[0][0]
    trials = []
    for seed, poses, order in selected:
        first, nearest = next(iter(poses)), order[0]
        errors = {key: distance(pos, reference) for key, pos in poses.items()}
        trials.append(dict(seed=seed, retained=len(poses), vinaFirst=first,
                           closestToCofold=nearest, originalRank=list(poses).index(nearest)+1,
                           agreementRmsd=distance(poses[nearest], xyz),
                           experimentalRmsd=dict(vinaFirst=errors[first], closestToCofold=errors[nearest],
                                                 bestAvailable=min(errors.values()))))
    return dict(panel=study.PANEL, predictions=MANIFEST, inputSha256=sha(raw), code=code,
                receptor=source, ligand=ccd, gaps=src['gaps'], alphaCarbons=count,
                receptorFitRmsd=fit, ligandAtoms=len(xyz), units='angstrom',
                cofoldExperimentalRmsd=distance(xyz, reference), trials=trials,
                note='One supplied prediction shared across seeds. Receptor-aligned heavy-atom symmetry RMSD. '
                     'Agreement does not measure affinity or validate the receptor state.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target', choices=[name for c in study.protocol()['cases']
                                           for name in ('_'.join(c['inputs'][:2]), c['code'])])
    parser.add_argument('prediction', type=Path)
    args = parser.parse_args()
    try:
        with args.prediction.open('rb') as fp:
            result = compare(args.target, fp.read(8_000_001))
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ValueError, OSError, RuntimeError) as exc:
        parser.error(str(exc))

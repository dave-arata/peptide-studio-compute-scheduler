"""Rebuild the public cofold inputs and the separate experimental archive."""
import argparse
import gzip
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem

CASES = [
    ('8Z3J', 'R75', 'B', 'Aha1 · benzbromarone', 'new'),
    ('9EHA', 'PTR', 'B', 'SHP2 N-SH2 · phosphotyrosine', 'new'),
    ('9ZU4', 'XHK', 'B', 'BRD9 · BZ2', 'transfer'),
    ('8ZCI', 'IZP', 'B', 'FABP3 · R-ibuprofen', 'transfer'),
    ('9KH4', 'RNQ', 'C', 'Galectin-8 · N-acetyllactosamine', 'transfer'),
]


def boltz_names(smiles, ideal):
    # boltz-community 2.16.2 labels SMILES atoms by element and canonical rank.
    raw = Chem.MolFromSmiles(smiles)
    mapping = raw.GetSubstructMatches(ideal, useChirality=True, uniquify=False)
    assert raw.GetNumAtoms() == ideal.GetNumAtoms() and len(mapping) == 1
    assert Chem.MolToSmiles(raw) == Chem.MolToSmiles(ideal)
    h = Chem.AddHs(raw)
    rank = Chem.CanonicalRankAtoms(h)
    counts = Counter()
    names = {}
    for i in sorted(range(len(rank)), key=rank.__getitem__):
        element = h.GetAtomWithIdx(i).GetSymbol().upper()
        counts[element] += 1
        names[i] = element + str(counts[element])
    return [names[i] for i in mapping[0]]


def build(source, folder):
    folder.mkdir(parents=True, exist_ok=True)
    if any(folder.iterdir()):
        raise ValueError('Choose an empty output directory.')
    hashes, inputs, answers = {}, [], {}

    def read(name):
        raw = (source/name).read_bytes()
        hashes[name] = sha256(raw).hexdigest()
        return raw.decode('utf-8')

    for code, ccd, label, title, group in CASES:
        target = gemmi.cif.read_string(read(code+'.cif')).sole_block()
        assert target.find_value('_entry.id') == code
        assert list(target.find_values('_entity_poly.pdbx_strand_id')) == ['A']
        assert target.find_value('_entity_src_gen.pdbx_gene_src_scientific_name').strip("'") == 'Homo sapiens'
        seq = gemmi.cif.as_string(target.find_value('_entity_poly.pdbx_seq_one_letter_code_can')).replace('\n', '')
        assert set(seq) <= set('ACDEFGHIKLMNPQRSTVWY')
        comp = gemmi.cif.read_string(read(ccd+'.cif')).sole_block()
        ideal = Chem.MolFromMolBlock(read(ccd+'_ideal.sdf'))
        desc = ['atom_id', 'type_symbol', 'pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal',
                'pdbx_model_Cartn_z_ideal']
        atoms = [list(row) for row in comp.find('_chem_comp_atom.', desc) if row[1] != 'H']
        names = [gemmi.cif.as_string(atom[0]) for atom in atoms]
        assert len(set(names)) == len(atoms) == ideal.GetNumAtoms()
        assert all(a[1].title() == b.GetSymbol() for a,b in zip(atoms, ideal.GetAtoms()))
        xyz = np.array([[float(v) for v in row[2:]] for row in atoms])
        assert np.max(np.abs(ideal.GetConformer().GetPositions() - xyz)) < .002
        perms = sorted(set(ideal.GetSubstructMatches(ideal, uniquify=False, useChirality=True, maxMatches=4097)))
        assert 0 < len(perms) < 4097
        form, token = ('smiles', Chem.MolToSmiles(ideal)) if ccd=='RNQ' else ('ccd', ccd)
        template = ('version: 1\nsequences:\n  - protein:\n      id: A\n'
                    f'      sequence: "{seq}"\n      msa: empty\n'
                    f'  - ligand:\n      id: B\n      {form}: "{token}"\n').encode()
        (folder/(code+'.yaml')).write_bytes(template)
        ca, ligand, author = {}, {}, set()
        cols = ('label_asym_id label_comp_id label_seq_id auth_seq_id occupancy type_symbol '
                'label_alt_id label_atom_id Cartn_x Cartn_y Cartn_z pdbx_PDB_model_num').split()
        for row in target.find('_atom_site.', cols):
            chain, res, index, number, occupancy, element, alt, atom, x, y, z, model = row
            assert model == '1'
            wt = float(occupancy)
            coord = [float(x), float(y), float(z)]
            atom = gemmi.cif.as_string(atom)
            if chain == 'A' and atom == 'CA' and element == 'C':
                j = int(index)
                assert 1 <= j <= len(seq) and gemmi.find_tabulated_residue(res).one_letter_code == seq[j-1]
                assert wt > 0
                ca.setdefault(j, []).append((-wt,alt,coord))
            if chain == label and element not in ('H','D'):
                assert res == ccd and atom in names and atom not in ligand and alt == '.' and wt >= .5
                assert atoms[names.index(atom)][1].upper() == element.upper()
                author.add(number)
                ligand[atom] = coord
        assert len(author) == 1 and set(names) == set(ligand) and len(ca) >= .75 * len(seq)
        predicted = boltz_names(token,ideal) if form=='smiles' else names
        bonds = [[bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()] for bd in ideal.GetBonds()]
        answers[code] = dict(ca=[[j,*min(ca[j])[2]] for j in sorted(ca)], ligand=[ligand[n] for n in names],
                             elements=[a[1].upper() for a in atoms], ccdNames=names,
                             names=predicted, bonds=bonds, maps=perms)
        inputs.append(dict(code=code, title=title, ligand=ccd, group=group, encoding=form,
                           release=target.find_values('_pdbx_audit_revision_history.revision_date')[0],
                           resolution=float(target.find_value('_refine.ls_d_res_high')),
                           uniprot=target.find_value('_struct_ref.pdbx_db_accession'), length=len(seq),
                           referenceAtoms=len(atoms), referenceCa=len(ca), referenceLigandChain=label,
                           authorLigandPosition=author.pop(), yaml=sha256(template).hexdigest()))
    blob = json.dumps(answers, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    (folder/'references.json.gz').write_bytes(gzip.compress(blob, mtime=0))
    protocol = dict(version=1, cases=inputs, seed=149, diffusionSamples=1, recyclingSteps=3, samplingSteps=200,
                    threshold=2, metric='receptor-CA-fit heavy-atom ligand graph symmetry RMSD',
                    arms=['plain','potentials'], references=sha256(blob).hexdigest(), sources=hashes)
    index = (json.dumps(protocol, indent=2, ensure_ascii=False)+'\n').encode()
    (folder/'panel.json').write_bytes(index)
    print('Panel SHA-256',sha256(index).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    build(args.source,args.output)

"""Rebuild the three offline BRD4 fixtures directly from PDB and CCD records."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

import gemmi
from rdkit import Chem
from rdkit.Chem import rdDepictor

HERE = Path(__file__).resolve().parent
CASES = [('4BJX', '73B', 1169), ('4LRG', '1XB', 201), ('4CLB', '83T', 1170)]


def xyz(line):
    return tuple(float(line[i:i+8]) for i in (30, 38, 46))


def ligand(ccd, code, coords):
    """Read CCD connectivity by atom name, independent of crystal positions."""
    graph = Chem.RWMol()
    ideal = {}
    index = {}
    for item in ccd.find('_chem_comp_atom.', ['atom_id', 'type_symbol', 'charge',
                       'pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal', 'pdbx_model_Cartn_z_ideal']):
        name, element, charge, *pos = item
        if element == 'H':
            continue
        atom = Chem.Atom(element.title())
        atom.SetFormalCharge(int(charge))
        index[name] = graph.AddAtom(atom)
        ideal[name] = tuple(map(float, pos))
    if set(coords) != set(index):
        raise ValueError('Incomplete crystal ligand')
    for a, b, order in ccd.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order']):
        if a in index and b in index:
            graph.AddBond(index[a], index[b], {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE}[order])
    mol = graph.GetMol()
    Chem.SanitizeMol(mol)
    mol.SetProp('_Name', code)
    expected = [Chem.MolToSmiles(Chem.MolFromSmiles(gemmi.cif.as_string(s)))
                for kind, s in ccd.find('_pdbx_chem_comp_descriptor.', ['type', 'descriptor'])
                if kind == 'SMILES_CANONICAL']
    if not expected:
        raise ValueError('Missing CCD stereochemistry check')

    def place(points):
        product = Chem.Mol(mol)
        conf = Chem.Conformer(len(index))
        for name, i in index.items():
            conf.SetAtomPosition(i, points[name])
        product.AddConformer(conf)
        Chem.AssignStereochemistryFrom3D(product)
        if set(expected) != {Chem.MolToSmiles(product)}:
            raise ValueError('Stereochemistry conflicts with the CCD graph')
        return product

    graph2d = place(ideal)
    rdDepictor.Compute2DCoords(graph2d)
    return Chem.MolToMolBlock(graph2d), Chem.MolToMolBlock(place(coords))


def build(folder, read):
    folder.mkdir(exist_ok=True, parents=True)
    sources, contents = {}, {}
    def fetch(url):
        raw = read(url)
        sources[url] = sha256(raw).hexdigest()
        return raw.decode('utf8')

    def save(name, text):
        raw = text.encode('ascii')
        contents[name] = sha256(raw).hexdigest()
        (folder/name).write_bytes(raw)

    for entry, code, number in CASES:
        lines = fetch(f'https://files.rcsb.org/download/{entry}.pdb').splitlines()
        ccd = gemmi.cif.read_string(fetch(f'https://files.rcsb.org/ligands/download/{code}.cif')).sole_block()
        protein, coords = [], {}
        for ln in lines:
            if not ln.startswith(('ATOM  ', 'HETATM')) or ln[21] != 'A' or ln[76:78].strip() == 'H':
                continue
            name, num = ln[12:16].strip(), int(ln[22:26])
            if ln.startswith('ATOM  ') and 44 <= num <= 168 and ln[16] in ' A' and name != 'OXT':
                protein.append((ln[:16] + ' ' + ln[17:]).rstrip())
            if ln.startswith('HETATM') and ln[17:20] == code and num == number:
                if ln[16] != ' ' or name in coords or float(ln[54:60]) != 1:
                    raise ValueError('Ambiguous ligand position')
                coords[name] = xyz(ln)
        if len(protein) != 1047 or len({ln[12:27] for ln in protein}) != 1047:
            raise ValueError('Unexpected chain A inventory')
        graph2d, xtal = ligand(ccd, code, coords)
        save(entry+'.pdb', '\n'.join(protein+['TER', 'END', '']))
        save(entry+'-input.mol', graph2d)
        save(entry+'-reference.mol', xtal)
    return dict(source_sha256=sources, fixture_sha256=contents)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New folder for rebuilt fixtures')
    target = parser.parse_args().output
    if target.exists():
        parser.error('Choose a new folder to avoid changing existing files.')
    result = build(target, lambda url: urlopen(url, timeout=30).read())
    if result != json.loads((HERE/'fixtures'/'manifest.json').read_bytes()):
        raise SystemExit('RCSB or derived files changed. Review provenance before use.')
    print('All downloaded records and derived files match the published hashes.')

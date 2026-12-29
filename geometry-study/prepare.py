"""Rebuild the ligand geometry study from local RCSB files. Preparation only, needs RDKit."""
import gzip
import json
import hashlib
from pathlib import Path
import sys
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

# Independent receptor, chain, CCD ID, supplied site landmarks and reference copy.
SMALL = [
    ('1UDU','PDE5 · tadalafil','2H40','A','CIA',[612,725,766,778,782,786,813,817,820],1003),
    ('1BRP','Retinol-binding protein · retinol','1BRQ','A','RTL',[19,27,35,36,45,63,76,91,93,97,122,133,135],183),
    ('1RFG','Purine nucleoside phosphorylase · guanosine','1M73','E','GMP',[86,88,200,201,219,243,257],290),
    ('4EY7','Acetylcholinesterase · donepezil','4EY4','A','E20',[72,74,86,124,203,286,295,297,337,338,341,447],604),
    ('1FKG','FKBP12 · SB3','2PPN','A','SB3',[26,36,37,46,54,55,56,59,82,87,91,99],108)]
base = Path(sys.argv[1])
dest = Path(sys.argv[2])
dest.mkdir(exist_ok=True,parents=True)
sources = {}


def file(name):
    raw = (base/name).read_bytes()
    sources[name] = hashlib.sha256(raw).hexdigest()
    return raw.decode('ascii').splitlines()


def select(code, chain, partner, ca=False):
    rows = []
    seen = set()
    for line in file(code+'.pdb'):
        if line.startswith('ENDMDL'):
            break
        if not (line.startswith('ATOM  ') and line[21] == chain and line[16] in ' A'
                and line[76:78].strip() in ('C','N','O','S') and float(line[54:60]) > 0):
            continue
        atom = line[12:16].strip()
        key = atom, line[22:27]
        if (ca and atom != 'CA') or key in seen:
            continue
        seen.add(key)
        rows.append(line[:16]+' '+line[17:21]+partner+line[22:54]+'  1.00  0.00          '+line[76:78])
    assert len(rows) > 50
    return rows


def pdb(chains):
    return ''.join('ATOM  %5d%s\n' % (i,l[11:]) for i,l in enumerate(sum(chains, []),1))


def ideal(comp):
    # Match by both element and ideal coordinate to preserve CCD atom IDs.
    import gemmi
    import numpy as np
    cif=gemmi.cif.read_string('\n'.join(file(comp+'.cif'))).sole_block()
    fields=['atom_id','type_symbol']+['pdbx_model_Cartn_'+axis+'_ideal' for axis in 'xyz']
    atoms=[[gemmi.cif.as_string(x) for x in r] for r in cif.find('_chem_comp_atom.',fields) if r[1] not in ('H','D')]
    coords={a[0]:list(map(float,a[2:])) for a in atoms}
    mol=Chem.MolFromMolBlock('\n'.join(file(comp+'_ideal.sdf')))
    assert len(coords)==len(atoms)==mol.GetNumAtoms()
    assert all(a[1].title()==b.GetSymbol() for a,b in zip(atoms,mol.GetAtoms()))
    assert np.max(np.abs(mol.GetConformer().GetPositions()-np.array(list(coords.values()))))<.002
    order=sorted(range(len(atoms)),key=lambda i:atoms[i][0])
    sorted_mol=Chem.RenumberAtoms(mol,order)
    block=Chem.MolToMolBlock(sorted_mol)
    check=Chem.MolFromMolBlock(block)
    assert Chem.MolToSmiles(check)==Chem.MolToSmiles(mol)
    return coords,MurckoScaffold.MurckoScaffoldSmiles(mol=mol),block


cases, inputs, refs = [], {}, {}
for code,title,a,chain,comp,anchors,copy in SMALL:
    coords, scaffold, block = ideal(comp)
    cases.append(dict(code=code,title=title,split="test",group=scaffold,track='ligand',chain=chain,inputs=[a,comp]))
    inputs[code] = dict(pdb=pdb([select(a,chain,'A')]),ligand=coords,anchors=anchors,mol=block)
    ref = {l[12:16].strip():[float(l[i:i+8]) for i in (30,38,46)] for l in file(code+'.pdb')
           if l.startswith('HETATM') and l[17:20]==comp and l[21]==chain and l[16] in ' A' and int(l[22:26])==copy
           and l[12:16].strip() in coords}
    assert ref.keys()==coords.keys()
    refs[code] = dict(pdb=pdb([select(code,chain,'A',True)]), ligand=ref)


def store(name, value):
    data = json.dumps(value, separators=(',',':'), sort_keys=True).encode()
    (dest/name).write_bytes(gzip.compress(data,mtime=0))
    return hashlib.sha256(data).hexdigest()


panel = dict(version=1, cases=cases, seeds=[149,401,613], threshold=2,
             samples=4096, keep=5, sources=sources,
             inputs=store('inputs.json.gz',inputs), answers=store('references.json.gz',refs))
raw = (json.dumps(panel, indent=2, ensure_ascii=False)+'\n').encode()
(dest/'panel.json').write_bytes(raw)
print('Panel', hashlib.sha256(raw).hexdigest())

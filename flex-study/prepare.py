"""Rebuild the flexible ranking study from local RCSB files. Preparation only, needs RDKit."""
import gzip
import json
import hashlib
from pathlib import Path
import sys
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

# Independent coordinates. Known pockets, one receptor chain, one named ligand per complex.
SMALL = [
    ('9R4G','T4 lysozyme L99A · indole','4W51','IND',[78,84,87,99,102,111,118,121,133,153],201),
    ('4J0R','BRD4 · dimethylisoxazole','4LYI','1H2',[81,82,87,94,97,140,146],205),
    ('1UY7','HSP90α · purine derivative','1YER','PU4',[48,52,54,58,93,97,138,184,186],1224),
    ('2BXD','Serum albumin · warfarin','1AO6','RWF',[195,199,211,214,218,222,238,242,257,290],2001)]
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
    # Extract only the CCD ideal conformer. Never copy model_Cartn coordinates.
    data = file(comp+'.cif')
    fields = [s.split('.')[1].strip() for s in data if s.startswith('_chem_comp_atom.')]
    values = [line.split() for line in data if line.startswith(comp+' ')]
    coords = {r[1]:[float(r[fields.index('pdbx_model_Cartn_'+axis+'_ideal')]) for axis in 'xyz']
              for r in values if len(r)==len(fields) and r[3]!='H'}
    mol = Chem.MolFromMolBlock('\n'.join(file(comp+'_ideal.sdf')))
    assert len(coords) == mol.GetNumHeavyAtoms()
    return coords, MurckoScaffold.MurckoScaffoldSmiles(mol=mol)


cases, inputs, refs = [], {}, {}
for code,title,a,comp,anchors,copy in SMALL:
    coords, scaffold = ideal(comp)
    cases.append(dict(code=code,title=title,split="test",group=scaffold,track='ligand',inputs=[a,comp]))
    inputs[code] = dict(pdb=pdb([select(a,'A','A')]),ligand=coords,anchors=anchors)
    ref = {l[12:16].strip():[float(l[i:i+8]) for i in (30,38,46)] for l in file(code+'.pdb')
           if l.startswith('HETATM') and l[17:20]==comp and l[21]=='A' and l[16] in ' A' and int(l[22:26])==copy
           and l[12:16].strip() in coords}
    assert ref.keys()==coords.keys()
    refs[code] = dict(pdb=pdb([select(code,'A','A',True)]), ligand=ref)


def store(name, value):
    data = json.dumps(value, separators=(',',':'), sort_keys=True).encode()
    (dest/name).write_bytes(gzip.compress(data,mtime=0))
    return hashlib.sha256(data).hexdigest()


panel = dict(version=1, cases=cases, seeds=[137,383,593], threshold=2,
             samples=4096, keep=5, sources=sources,
             inputs=store('inputs.json.gz',inputs), answers=store('references.json.gz',refs))
raw = (json.dumps(panel, indent=2, ensure_ascii=False)+'\n').encode()
(dest/'panel.json').write_bytes(raw)
print('Panel', hashlib.sha256(raw).hexdigest())

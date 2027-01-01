"""Rebuild the fixed recovery study from local RCSB files. Preparation only, needs RDKit."""
import gzip
import json
import hashlib
from pathlib import Path
import sys
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

# code, title, partition, group, free partners, free chains, reference chains
ABS = [
    ('1AHW','5G9 · tissue factor','development','5G9','1FGN','1TFH','LHA','ABC'),
    ('1WEJ','E8 · cytochrome c','test','E8','1QBL','1HRC','LHA','LHF'),
    ('3MXW','5E1 · hedgehog domain','test','5E1','3MXV','3M1N','LHA','LHA')]
# The pocket is defined in the unbound protein by a list of Cα site IDs.
SMALL = [
    ('3PTB','Trypsin · benzamidine','development','2PTN','BEN',[189,195,216,226],None),
    ('1STP','Streptavidin · biotin','test','1SWB','BTN',[27,43,79,128],None),
    ('3HS4','Carbonic anhydrase II · acetazolamide','development','2CBA','AZM',[94,96,119,131,198,199],701),
    ('2DRI','Ribose-binding protein · ribose','test','1URP','RIP',[13,15,16,89,90,141,190,215,235],272)]
base = Path(sys.argv[1])
dest = Path(sys.argv[2])
dest.mkdir(exist_ok=True)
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
    mol = Chem.MolFromMolBlock('\n'.join(file(comp+'.sdf')))
    assert len(coords) == mol.GetNumHeavyAtoms()
    return coords, MurckoScaffold.MurckoScaffoldSmiles(mol=mol)


cases, inputs, refs = [], {}, {}
for code,title,split,family,a,b,unbound,bound in ABS:
    cases.append(dict(code=code,title=title,split=split,group=family,track='antibody',inputs=[a,b]))
    inputs[code] = dict(pdb=pdb([select(src,c,out) for src,c,out in zip([a,a,b],unbound,'LHY')]))
    refs[code] = dict(pdb=pdb([select(code,c,out,True) for c,out in zip(bound,'LHY')]))
for code,title,split,a,comp,anchors,copy in SMALL:
    coords, scaffold = ideal(comp)
    cases.append(dict(code=code,title=title,split=split,group=scaffold,track='ligand',inputs=[a,comp]))
    inputs[code] = dict(pdb=pdb([select(a,'A','A')]),ligand=coords,anchors=anchors)
    ref = {l[12:16].strip():[float(l[i:i+8]) for i in (30,38,46)] for l in file(code+'.pdb')
           if l.startswith('HETATM') and l[17:20]==comp and (copy is None or int(l[22:26])==copy)
           and l[12:16].strip() in coords}
    assert ref.keys()==coords.keys()
    refs[code] = dict(pdb=pdb([select(code,'A','A',True)]), ligand=ref)


def store(name, value):
    data = json.dumps(value, separators=(',',':'), sort_keys=True).encode()
    (dest/name).write_bytes(gzip.compress(data,mtime=0))
    return hashlib.sha256(data).hexdigest()


panel = dict(version=1, cases=cases, seeds=[127,331,557], threshold=2,
             samples=dict(antibody=64, ligand=512), keep=5, sources=sources,
             inputs=store('inputs.json.gz',inputs), answers=store('references.json.gz',refs))
raw = (json.dumps(panel, indent=2, ensure_ascii=False)+'\n').encode()
(dest/'panel.json').write_bytes(raw)
print('Panel', hashlib.sha256(raw).hexdigest())

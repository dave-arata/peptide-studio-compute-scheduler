"""Create the independent receptor-context panel from local RCSB PDB + CCD files.

Use python prepare.py SOURCE_DIRECTORY OUTPUT_DIRECTORY, with gemmi, NumPy and RDKit.
Sources, search landmarks and assembly details are described in SOURCES.md.
A reference entry or ligand location is never used to define the input pocket.
"""
import gzip
import json
import hashlib
from pathlib import Path
import sys
import numpy as np
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

# Answer, title, unbound form, alternate form, CCD ligand, site landmarks,
# answer residue number. All original primary chains use PDB author chain A.
SMALL = [
    ('5Y0G','FABP4 · 8JL','3RZY','7FZA','8JL',[19,23,25,32,40,55,57,59,75,93,106,116,126,128],200),
    ('3TCT','Transthyretin · tafamidis','3CFM','3D2T','3MI',[15,17,106,108,110,117,119],128),
    ('5EXO','Galectin-3 · 5SY','3ZSL','3ZSM','5SY',[144,158,160,162,165,174,181,184,186],302),
    ('1FTM','GluA2 · AMPA','1FTO','1FW0','AMQ',[61,89,91,96,138,142,143,193,196],428),
    ('5I3V','BACE1 · aminoquinoline','1W50','1W51','68M',[30,32,33,35,71,72,108,198,228,230,231,232,235],404)]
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
        # 3D2T A119 has a single observed side chain recorded as altloc C.
        labels = ' C' if code=='3D2T' and line[17:27]=='THR A 119 ' else ' A'
        if not (line.startswith('ATOM  ') and line[21] == chain and line[16] in labels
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


def xyz(x):
    return np.array([float(x[i:i+8]) for i in (30,38,46)])
def line_at(x,q):
    return x[:30]+''.join('%8.3f'%v for v in q)+x[54:]

def clean(rows):
    return [x for x in rows if int(x[22:26])>=1]

def align(a,b):
    def ca(r): return {x[22:27]:xyz(x) for x in r if x[12:16].strip()=='CA' and x[21]=='A'}
    caa,cab=ca(a),ca(b)
    common=sorted(caa.keys() & cab.keys())
    x,y=[np.array([c[k] for k in common]) for c in (caa,cab)]
    xc=x.mean(0)
    yc=y.mean(0)
    u,_,v=np.linalg.svd((y-yc).T@(x-xc))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return [line_at(line,(xyz(line)-yc)@rot+xc) for line in b],len(x),np.sqrt(np.mean(np.sum(((y-yc)@rot+xc-x)**2,axis=1)))

def assembly(code, tetramer, ca=False):
    chains = ['A','B'] if tetramer else ['A']
    rows = [row for chain in chains for row in select(code,chain,chain,ca)
            if int(row[22:26])>=1]
    if tetramer:
        # BIOMT 2 in biological assembly 1. A/B -> C/D.
        mat = np.array([list(map(float,l.split()[4:])) for l in file(code+'.pdb')
                        if l.startswith('REMARK 350   BIOMT') and l.split()[3]=='2'])
        assert mat.shape==(3,4)
        rows += [line_at(row[:21]+{'A':'C','B':'D'}[row[21]]+row[22:],
                         mat[:,:3] @ xyz(row)+mat[:,3]) for row in rows]
    return rows


def ligand_copy(code,comp,copy,coords,alt):
    ref = {l[12:16].strip():xyz(l).tolist() for l in file(code+'.pdb')
           if l.startswith('HETATM') and l[17:20]==comp and l[21]=='A'
           and l[16] in (' ',alt) and int(l[22:26])==copy and l[12:16].strip() in coords}
    assert ref.keys()==coords.keys()
    return ref


cases, inputs, refs = [], {}, {}
for code,title,a,b,comp,anchors,copy in SMALL:
    coords, scaffold, block = ideal(comp)
    tetramer = code == '3TCT'
    anchor_chains = ['A','C'] if tetramer else ['A']
    primary = assembly(a,tetramer)
    second,n,rms = align(primary,assembly(b,tetramer))
    assert n>100 and rms<5
    for model in (primary,second):
        for chain in anchor_chains:
            assert set(anchors)<={int(l[22:26]) for l in model if l[21]==chain and l[12:16].strip()=='CA'}
    print(code,'common CA',n,'fit',round(rms,3))
    cases.append(dict(code=code,title=title,split="test",group=scaffold,track='ligand',
                      chain='A',inputs=[a,comp,b]))
    inputs[code] = dict(pdb=pdb([primary]),altPdb=pdb([second]),ligand=coords,anchors=anchors,
                        altAnchors=anchors,anchorChains=anchor_chains,mol=block)

# All receptor preparation is complete before any answer entry is read.
for code,_,_,_,comp,_,copy in SMALL:
    coords = inputs[code]['ligand']
    refs[code] = dict(pdb=pdb([assembly(code,False,True)]),
                      ligand=ligand_copy(code,comp,copy,coords,'A'))
    if code == '3TCT':
        refs[code]['alternateLigand'] = ligand_copy(code,comp,copy,coords,'B')


def store(name, value):
    data = json.dumps(value, separators=(',',':'), sort_keys=True).encode()
    (dest/name).write_bytes(gzip.compress(data,mtime=0))
    return hashlib.sha256(data).hexdigest()


panel = dict(version=1, cases=cases, seeds=[149,401,613], threshold=2,
             keep=5, sources=sources,
             inputs=store('inputs.json.gz',inputs), answers=store('references.json.gz',refs))
raw = (json.dumps(panel, indent=2, ensure_ascii=False)+'\n').encode()
(dest/'panel.json').write_bytes(raw)
print('Panel', hashlib.sha256(raw).hexdigest())

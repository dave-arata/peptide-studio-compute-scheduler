"""Create the independent ligand-state panel from local RCSB PDB + CCD files.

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

# Answer, title, input, water-support crystal, CCD, receptor landmarks and copy ID.
# All PDB chains are author A. Only listed input IDs contribute to preparation.
SMALL = [
    ('5KGD','PIM-1 · pyridylbenzimidazole','1XQZ','4JX3','6SL',[44,52,67,104,120,121,123,174,185,195],420),
    ('4C9X','MTH1 · S-crizotinib','6JVF','6AA3','VHS',[9,27,33,72,81,83,117,119,120,123,139],1157),
    ('1NDW','Adenosine deaminase · FR221647','1VFL','1KRM','FR2',[12,14,17,62,65,66,70,181,182,211,214,238,262,292,295,296],1001),
    ('7AWC','PPARγ · rosiglitazone','6L8B','1PRG','BRL',[247,281,282,285,286,288,289,323,326,327,330,341,342,363,449,473],501)]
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


def xyz(x):
    return np.array([float(x[i:i+8]) for i in (30,38,46)])


def ca(rows):
    return {int(x[22:26]):xyz(x) for x in rows if x[12:16].strip()=='CA' and x[26]==' '}


def align(a,b):
    # Match author residue numbers and align support crystal onto the input.
    x, y = ca(a), ca(b)
    common=sorted(x.keys() & y.keys())
    a,b=[np.array([c[k] for k in common]) for c in (x,y)]
    xc,yc=a.mean(0),b.mean(0)
    u,_,v=np.linalg.svd((b-yc).T@(a-xc))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    transform=lambda points:(points-yc)@rot+xc
    rms=np.sqrt(np.mean(np.sum((transform(b)-a)**2,axis=1)))
    assert len(common)>100 and rms<3.
    return transform,len(common),round(float(rms),4)


def extras(code,names):
    return [l for l in file(code+'.pdb') if l.startswith('HETATM')
            and l[17:20].strip() in names and l[16] in ' A' and l[21]=='A'
            and l[76:78].strip() not in ('H','D') and float(l[54:60])>=.5]


def rid(l):
    return l[21]+':'+l[22:27].strip()


def site(apo,other,rows,anchors):
    support=select(other,'A','A')
    move,n,rms=align(rows,support)
    x=ca(rows)
    ctr=np.mean([x[i] for i in anchors],axis=0)
    oxygens=extras(apo,{'HOH'})
    matches=extras(other,{'HOH'})
    polar=np.array([xyz(l) for l in rows if l[76:78].strip() in ('N','O')])
    second=move(np.array([xyz(l) for l in matches]))
    dist=lambda a,b:np.linalg.norm(a-b,axis=-1)
    candidates=[]
    for l in oxygens:
        p=xyz(l)
        d=float(dist(p,ctr))
        if d>7 or dist(p,polar).min()>3.5:
            continue
        for j in np.where(dist(second,p)<=1.)[0]:
            candidates.append((float(dist(p,second[j])),d,l,matches[j]))
    pairs=[]
    used1,used2=set(),set()
    for delta,d,l,m in sorted(candidates):
        if rid(l) in used1 or rid(m) in used2:
            continue
        used1.add(rid(l))
        used2.add(rid(m))
        pairs.append((d,dict(id=rid(l),xyz=xyz(l).tolist(),support=other+':'+rid(m),
                             distance=round(delta,4))))
    waters=[w for d,w in sorted(pairs,key=lambda v:v[0])[:3]]
    ions=[dict(id=rid(l),xyz=xyz(l).tolist(),element=l[76:78].strip().title())
          for l in extras(apo,{'MG','CA','ZN'}) if dist(xyz(l),ctr)<=7.]
    gaps=[]
    ids=sorted(x)
    for a,b in zip(ids,ids[1:]):
        if b-a>1 or dist(x[a],x[b])>4.5:
            gaps.append(dict(left=a,right=b,distance=round(float(min(dist(x[a],ctr),dist(x[b],ctr))),4)))
    print(apo,'center',ctr.round(2),'matches',n,rms,'waters',len(pairs),waters,'ions',ions,'gaps',gaps)
    return dict(waters=waters,ions=ions,gaps=gaps,waterFit=dict(matched=n,rmsd=rms))


cases, inputs, refs = [], {}, {}
for code,title,a,b,comp,anchors,copy in SMALL:
    coords, scaffold, block = ideal(comp)
    primary = select(a,'A','A')
    cases.append(dict(code=code,title=title,split='test',group=scaffold,track='ligand',
                      chain='A',inputs=[a,comp,b]))
    inputs[code] = dict(pdb=pdb([primary]),ligand=coords,anchors=anchors,
                        anchorChains=['A'],mol=block,**site(a,b,primary,anchors))

# No bound coordinate file is parsed until all four search inputs are ready.
for code,_,_,_,comp,_,copy in SMALL:
    ref = {l[12:16].strip():xyz(l).tolist() for l in file(code+'.pdb')
           if l.startswith('HETATM') and l[17:20]==comp and l[21]=='A'
           and l[16] in ' A' and int(l[22:26])==copy and l[12:16].strip() in inputs[code]['ligand']}
    assert ref.keys()==inputs[code]['ligand'].keys()
    refs[code]=dict(pdb=pdb([select(code,'A','A',True)]),ligand=ref)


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

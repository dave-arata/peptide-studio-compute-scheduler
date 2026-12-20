"""Review a prepared single-chain protein against Designer's frozen atom map.

The PDB check covers identity, ordering and local peptide continuity. It does
not infer chemistry from coordinates or certify unreported bonds or charges.
"""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from studio_designer import AMINO


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(',',':'), allow_nan=False).encode()


def atoms(pdb):
    for s in pdb.splitlines():
        if s.startswith('ENDMDL'):
            break
        if s.startswith(('ATOM  ','HETATM')):
            yield ((s[21].strip(),int(s[22:26]),s[26].strip(),s[17:20].strip(),
                    s[12:16].strip(),s[76:78].strip().upper()),s)


def match_map(rows, original):
    if not rows or len(rows)!=len(original):
        raise ValueError('Incomplete Designer atom map.')
    occurrences=Counter()
    sites=Counter()
    prev=None
    for ((chain,n,ic,res,name,element),s),entry in zip(rows,original):
        index=(chain,n,ic,s.startswith('HETATM'))
        if (index,res)!=prev:
            occurrences[index]+=1
            prev=(index,res)
        site=(*index,occurrences[index]-1,name,element,s[16].strip())
        expected=[*site,sites[site]]
        sites[site]+=1
        key=json.loads(entry['key'])
        xyz=entry['position']
        if (key!=expected or entry.get('serial')!=int(s[6:11]) or len(xyz)!=3 or
                not all(abs(x-float(s[30+8*i:38+8*i]))<=0.000501 for i,x in enumerate(xyz))):
            raise ValueError('The atom map does not match the exported PDB. Resolve ambiguous atoms.')


def chain_sites(rows, label, errors):
    """Preserve contiguous residue runs, even when an identifier occurs twice."""
    residues=[]
    xyz={}
    for key,s in rows:
        residue=key[:4]
        if not residues or residue!=residues[-1]:
            residues.append(residue)
        # Match both atom name and element. Reprotonation can change hydrogen
        # sites and counts without affecting heavy-atom backbone continuity.
        if key[4:] in {('CA','C'),('C','C'),('N','N')}:
            xyz[key[:5]]=tuple(float(s[i:i+8]) for i in (30,38,46))
    if len({r[:3] for r in residues})!=len(residues):
        errors.append(label+' contains repeated or interleaved residue positions.')
    if any(r+('CA',) not in xyz for r in residues):
        errors.append(label+' contains residues without an alpha carbon (CA).')
    for a,b in zip(residues,residues[1:]):
        c,n=xyz.get(a+('C',)),xyz.get(b+('N',))
        if c is None or n is None or not 1.0<=math.dist(c,n)<=1.8:
            errors.append(label+' has a missing or out-of-range peptide C–N link (1.0–1.8 Å).')
            break
    return residues


def compare(source, original, protein, chain):
    src=list(atoms(source))
    match_map(src,original)
    dst=list(atoms(protein))
    if not chain:
        chain=next((k[0] for k,s in src if s.startswith('ATOM') and k[4:] == ('CA','C')),None)
    def chosen(k,s):
        return k[0]==chain and s.startswith('ATOM')
    def heavy(k):
        return k[-1] not in ('H','D','T')
    mobile=[(k,s) for k,s in src if chosen(k,s)]
    if not mobile or not dst:
        raise ValueError('No matching prepared protein chain.')
    errors=[]
    if any(not s.startswith('ATOM') or s[16]!=' ' or not float(s[54:60])>0 for k,s in dst):
        errors.append('Prepared protein contains unexpected record types, alternates or zero occupancy.')
    if any(s[16]!=' ' or not float(s[54:60])>0 for k,s in mobile):
        errors.append('Resolve alternate or zero-occupancy sites on the selected chain.')
    if any(k[3] not in AMINO for k,s in mobile):
        errors.append('Only standard protein residues are supported.')
    if any(k[0]==chain and s.startswith('HETATM') and
           (k[3] in AMINO or k[3] in {'MSE','ACE','NME','NH2','SEP','TPO','PTR','HYP','CSO'} or
            k[4:]==('CA','C')) for k,s in src):
        errors.append('Selected chain includes modified or capped residues.')
    for label,raw in [('Input',source),('Prepared protein',protein)]:
        lines=raw.splitlines()
        if any(s.startswith(('LINK  ','SSBOND','CONECT','MODRES')) for s in lines):
            errors.append(label+' contains explicit links, disulfides or modifications requiring review.')
        active=None
        segments=0
        for s in lines:
            if s.startswith('ENDMDL'):
                break
            if s.startswith('TER'):
                active=None
            elif s.startswith('ATOM  '):
                current=s[21:22].strip()
                if current==chain and current!=active:
                    segments+=1
                active=current
        if segments>1:
            errors.append(label+' contains multiple segments with the selected chain ID.')
    before=Counter(k for k,s in mobile if heavy(k))
    after=Counter(k for k,s in dst if heavy(k))
    if not before or any(c!=1 for c in [*before.values(),*after.values()]):
        errors.append('Empty or ambiguous heavy-atom identities.')
    missing=before-after
    added=after-before
    if missing:
        errors.append('Missing or renamed protein heavy atoms. Inspect the atom map.')
    if any(k[4:]!=('OXT','O') or k[:4]!=mobile[-1][0][:4] for k in added):
        errors.append('New heavy atoms beyond the terminal oxygen need review.')
    residues=chain_sites(mobile,'Input',errors)
    if residues!=chain_sites(dst,'Prepared protein',errors):
        errors.append('Residue sequence, chain or insertion codes changed.')
    # Retain indices into the frozen map and prepared topology, even for exclusions.
    by_site={k:i for i,(k,s) in enumerate(dst) if heavy(k)}
    matched=set()
    mapping=[]
    for i,(k,s) in enumerate(src):
        j=by_site.get(k) if chosen(k,s) else None
        if j is not None:
            matched.add(j)
        status=('excluded' if not chosen(k,s) else 'reprotonated' if not heavy(k)
                else 'missing' if j is None else 'matched')
        mapping.append([i,j,status])
    mapping.extend([None,j,'added'] for j in range(len(dst)) if j not in matched)
    drop=Counter((k[0] or 'blank') for k,s in src if not chosen(k,s))
    removed=sum(drop.values())
    notes=f'Chain {chain or "blank"} · {len(residues)} residues · {len(matched)} heavy atoms mapped. '
    notes+=f'{len(dst)-len(matched)} added (including {sum(not heavy(k) for k,s in dst)} hydrogens). '
    notes+=f'{sum(not heavy(k) for k,s in mobile)} input hydrogens replaced. '
    notes+=f'{removed} atoms excluded from other chains or HETATM records.'
    if removed:
        notes+=' Excluded by chain: '+', '.join(f'{k} ({v})' for k,v in sorted(drop.items()))+'.'
    return dict(ok=not errors,summary=notes,issues=errors,matched=len(matched),
                missing=sum(missing.values()),added=len(dst)-len(matched),excluded=removed),mapping


def verify_files(out, digest):
    base=Path(out)/'models/PDB'
    protocol=json.loads((out/'protocol.json').read_bytes())
    model=json.loads((base/'model.json').read_bytes())
    files=json.loads((base/'integrity.json').read_bytes())
    if (protocol.get('pdb_sha256')!=digest or model.get('reference_sha256')!=digest or
            set(files)!={'protein.pdb','system.xml','start_nm.npy','model.json'} or
            model.get('system_sha256')!=files['system.xml'] or
            any(sha((base/k).read_bytes())!=v for k,v in files.items())):
        raise ValueError('Prepared system differs from the frozen structure or file checksums.')
    return dict(hashes=files, protocol=sha(encoded(protocol)))


def review(out, manifest, digest, key):
    checks=verify_files(out,digest)
    base=Path(out)/'models/PDB'
    original=(base/'input.pdb').read_bytes()
    if sha(original)!=digest:
        raise ValueError('Preparation used a different input.')
    info,mapping=compare(original.decode(),manifest['atoms'],(base/'protein.pdb').read_text(),
                         manifest['settings']['chain'])
    data=dict(version=1,key=key,source=digest,topology=info,inputs=checks,
              columns=['snapshot_index_0','protein_index_0','action'],mapping=mapping)
    data['token']=sha(encoded(data))
    return data

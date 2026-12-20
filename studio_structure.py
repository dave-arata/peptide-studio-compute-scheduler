"""Inspect residue identities and nearby contacts before launching a long job."""
import csv
import hashlib
import math
from pathlib import Path

MODELS={}


def specs():
    return [dict(id='inspect',title='Structure inspection',env='main',resource='cpu',
        description='Check chains, residue identities and nearby heavy-atom contacts in the first coordinate model before starting a run.',
        fields=[
            dict(key='peptide',kind='peptide',label='Peptide or protein',options=list(MODELS),default='',allowPdb=True),
            dict(key='chain',kind='text',label='Chain ID',default='',optional=True,help='Leave blank to examine all chains.'),
            dict(key='positions',kind='text',label='Residue numbers',default='',optional=True,help='Comma-separated PDB numbers. Clear to report chain coverage only.'),
            dict(key='radius',kind='float',label='Contact radius (Å)',default=4.0,min=1,max=10)
        ])]


def validate(task_id,p):
    positions=[int(n.strip()) for n in p['positions'].split(',') if n.strip()]
    if len(positions)>32 or len(p['chain'])>1:
        raise ValueError('Select up to 32 residue numbers and a single chain ID.')


def run(task_id,p,out):
    path=MODELS.get(p['peptide'],Path(p['peptide']))
    raw=path.read_bytes()
    residues={}
    chains={}
    for line in raw.decode('ascii','replace').splitlines():
        if line.startswith('ENDMDL'):
            break
        if not line.startswith('ATOM  ') or line[16] not in ' A' or line[76:78].strip() in ('H','D'):
            continue
        ch=line[21].strip()
        if p['chain'] and ch!=p['chain']:
            continue
        n=int(line[22:26])
        key=(ch,n,line[26].strip(),line[17:20].strip())
        residues.setdefault(key,[]).append(tuple(float(line[i:i+8]) for i in (30,38,46)))
        chains.setdefault(ch,set()).add(n)
    if not residues:
        raise ValueError('No protein atoms matched the selected chain.')
    print('PROGRESS 25 Reading protein coordinates',flush=True)
    summary=[path.name, 'SHA256 '+hashlib.sha256(raw).hexdigest(), 'First model, alternate A where present. PDB residue numbering.']
    for ch,nums in chains.items():
        ns=sorted(nums)
        summary.append(f'Chain {ch or "(blank)"}   {len(ns)} positions   {ns[0]}–{ns[-1]}')
    positions=[int(n.strip()) for n in p['positions'].split(',') if n.strip()]
    with (out/'contacts.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['chain','residue','insertion','name','neighbor_chain','neighbor_residue','neighbor_insertion','neighbor_name','min_distance_A'])
        for n in positions:
            keys=[k for k in residues if k[1]==n]
            summary.append(str(n)+'   '+(', '.join(k[0]+' '+k[3]+k[2] for k in keys) or 'absent'))
            for key in keys:
                for adjacent,xyz in residues.items():
                    if key==adjacent:
                        continue
                    distance=min(math.dist(a,b) for a in residues[key] for b in xyz)
                    if distance<=p['radius']:
                        w.writerow([*key,*adjacent,round(distance,4)])
    summary.extend(['','Contacts include adjacent residues. Distances describe these coordinates only.'])
    (out/'report.txt').write_text('\n'.join(summary),encoding='utf-8')
    print('PROGRESS 100 Chain report and contact table saved',flush=True)

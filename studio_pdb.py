"""Search the public RCSB archive and keep an immutable local structure cache."""
import hashlib
import io
import json
from pathlib import Path
import re
import urllib.error
import urllib.parse
import urllib.request
import uuid

CACHE=Path(__file__).resolve().parent/'runs/studio-queue/structures'
CODE=re.compile(r'(?:[1-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})')
PAGE=15


def fetch(url,limit=4_000_000):
    req=urllib.request.Request(url,headers={'User-Agent':'PeptideStudio/1.1 (structure selection)'})
    with urllib.request.urlopen(req,timeout=16) as response:
        data=response.read(limit+1)
        if len(data)>limit:
            raise ValueError('The archive file exceeds the local size limit. Select a smaller structure.')
        return data


def search(text,start=0):
    text=text.strip()
    start=int(start)
    if not 2<=len(text)<=150 or start<0:
        raise ValueError('Enter a protein name, gene or PDB ID.')
    if CODE.fullmatch(text.upper()):
        ids=[text.upper()]
        total=1
    else:
        query={'query':{'type':'terminal','service':'full_text','parameters':{'value':text}},
               'return_type':'entry','request_options':{'paginate':{'start':start,'rows':PAGE}}}
        url='https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(json.dumps(query))
        found=json.loads(fetch(url) or b'{}')
        ids=[r['identifier'].upper() for r in found.get('result_set',[]) if CODE.fullmatch(r['identifier'].upper())]
        total=int(found.get('total_count',0))
    if not ids:
        return {'hits':[], 'total':0}
    query='{entries(entry_ids:'+json.dumps(ids)+'){rcsb_id struct{title} exptl{method} rcsb_entry_info{resolution_combined} polymer_entities{entity_poly{pdbx_strand_id type}}}}'
    result=json.loads(fetch('https://data.rcsb.org/graphql?query='+urllib.parse.quote(query)))
    entries=(result.get('data') or {}).get('entries') or []
    if result.get('errors') and not entries:
        raise ValueError('RCSB could not return structure information. Retry the search.')
    hits=[]
    for rec in entries:
        if not rec or rec.get('rcsb_id','').upper() not in ids:
            continue
        code=rec['rcsb_id'].upper()
        res=(rec.get('rcsb_entry_info') or {}).get('resolution_combined')
        how=' / '.join(m['method'].title() for m in rec.get('exptl') or [])
        chains=[]
        for item in rec.get('polymer_entities') or []:
            p=item.get('entity_poly') or {}
            if 'polypeptide' in (p.get('type') or '').lower():
                chains.extend((p.get('pdbx_strand_id') or '').split(','))
        desc=[how, f'{res[0]:g} Å' if res else '', 'Protein chains '+', '.join(chains) if chains else 'No protein chains']
        hits.append(dict(code=code,title=' '.join((rec['struct'].get('title') or code).split()),
                         detail='    ·    '.join(filter(None,desc)),protein=bool(chains)))
    hits.sort(key=lambda h:ids.index(h['code']))
    return dict(hits=hits,total=total if hits else 0)


def store(data,name):
    if not 0<len(data)<=32_000_000:
        raise ValueError('Choose a PDB file smaller than 32 MB.')
    if not any(line.startswith(b'ATOM  ') and line[12:16].strip()==b'CA' for line in data.splitlines()):
        raise ValueError('The structure has no protein C-alpha coordinates.')
    digest=hashlib.sha256(data).hexdigest()
    name=re.sub('[^a-zA-Z0-9_-]','_',name)[:48] or 'protein'
    CACHE.mkdir(parents=True,exist_ok=True)
    path=CACHE/(name+'-'+digest[:12]+'.pdb')
    if path.exists():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError('The cached file has changed. Please check the structure folder.')
    else:
        temp=path.with_suffix('.'+uuid.uuid4().hex+'.tmp')
        temp.write_bytes(data)
        temp.replace(path)
    return str(path)


def import_local(filename):
    path=Path(filename)
    if path.suffix.lower()!='.pdb' or not path.is_file() or path.stat().st_size>32_000_000:
        raise ValueError('Choose an existing protein PDB file up to 32 MB.')
    if path.parent.resolve()==CACHE.resolve():
        if hashlib.sha256(path.read_bytes()).hexdigest()[:12]!=path.stem.rsplit('-',1)[-1]:
            raise ValueError('Cached coordinates have changed. Import a fresh copy.')
        return str(path)
    return store(path.read_bytes(),path.stem)


def download(code):
    if not CODE.fullmatch(code):
        raise ValueError('Select a valid PDB entry.')
    url='https://files.rcsb.org/download/'+code
    try:
        raw=fetch(url+'.pdb',32_000_000)
        if raw[:6]!=b'HEADER' or raw[62:66].strip().upper()!=code.encode():
            raise ValueError('The structure identifier returned by RCSB did not match the selection.')
    except urllib.error.HTTPError as exc:
        if exc.code!=404:
            raise
        from openmm.app import PDBxFile, PDBFile
        cif=fetch(url+'.cif',32_000_000).decode('utf-8')
        if not cif.lower().startswith('data_'+code.lower()):
            raise ValueError('Unexpected structure identifier in the mmCIF file.')
        model=PDBxFile(io.StringIO(cif))
        f=io.StringIO()
        if model.topology.getNumAtoms()>99999 or any(len(c.id)>1 for c in model.topology.chains()):
            raise ValueError('This entry cannot be represented as a single PDB file. Import a protein chain separately.')
        PDBFile.writeFile(model.topology,model.positions,f,keepIds=True)
        raw=f.getvalue().encode()
    return store(raw,code)

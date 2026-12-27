"""Scheduler contract for masked, anchor-constrained loop ensembles."""
import csv
import json
from itertools import combinations
import math
from pathlib import Path

from studio_variants import SIDE, encoded, number, sha

TASK='analysis_loops'
METHOD='anchored-loop-v1'
BACKBONE={'N','CA','C','O'}


def specs():
    return [dict(id=TASK,title='Predict loop conformations',resource='cpu',env='main',
        description='Generate a ranked ensemble for an observed loop with fixed anchors. Select a CDR in Designer or reuse its saved plan and matching PDB. Geometric ranking only.',
        fields=[
            dict(key='peptide',label='Parent structure',kind='peptide',default='',allowPdb=True,models=True,
                 options=[],help='Use the exact parent PDB from a Designer loop prediction.'),
            dict(key='batch',label='Loop plan JSON',kind='file',default='',
                 help='Use batch.json from the same frozen job. Each plan specifies templates, sampling and the random seed.')])]


def settings(opts):
    if not isinstance(opts,dict) or set(opts)!={'sites','seed','attempts','keep'}:
        raise ValueError('Expected loop sites, seed, attempt count and ensemble size.')
    for key,lo,hi in [('seed',0,2147483647),('attempts',16,4096),('keep',1,20)]:
        if type(opts[key])!=int or not lo<=opts[key]<=hi:
            raise ValueError(f'Choose an integer {key} between {lo} and {hi}.')
    if opts['keep']>opts['attempts']:
        raise ValueError('Cannot keep more models than attempts.')
    if not isinstance(opts['sites'],list) or not 2<=len(opts['sites'])<=18:
        raise ValueError('Select a loop of 2 to 18 residues.')
    prev=None
    for site in opts['sites']:
        if (not isinstance(site,dict) or set(site)!={'ri','atoms'} or type(site['ri'])!=int or
                not 1<=site['ri']<100000 or (prev is not None and prev+1!=site['ri']) or
                not isinstance(site['atoms'],list) or not 4<=len(site['atoms'])<=14):
            raise ValueError('Choose a contiguous internal loop with heavy atom templates.')
        prev=site['ri']
        names=set()
        for atom in site['atoms']:
            if (not isinstance(atom,dict) or set(atom)!={'name','element','x','y','z'} or
                    not isinstance(atom['name'],str) or not atom['name'] or atom['name'] in names or
                    atom['element']!=atom['name'][0] or
                    any(not number(atom[axis]) or abs(atom[axis])>=10000 for axis in 'xyz')):
                raise ValueError('Invalid atom in loop template.')
            names.add(atom['name'])
        if not BACKBONE<=names or names-BACKBONE not in SIDE.values():
            raise ValueError('Provide one complete standard heavy atom template per site.')
    return opts


def parent(raw,opts):
    """Verify identity and topology, without using the native loop as a geometric target."""
    start=opts['sites'][0]['ri']
    end=opts['sites'][-1]['ri']
    prev=None
    ri=-1
    records={}
    links=[]
    external=[]
    for line in raw.decode('utf8','replace').splitlines():
        record=line[:6].strip()
        if record in ('END','ENDMDL'):
            break
        if record=='TER':
            if start-1<=ri<=end:raise ValueError('The loop and anchors must be in one segment.')
            prev=None
        elif record in ('LINK','SSBOND','MODRES'):
            links.append(line)
        elif record=='CONECT':
            ids=[line[i:i+5].strip() for i in range(6,len(line),5)]
            if ids:external.extend((ids[0],i) for i in ids[1:] if i)
        elif record in ('ATOM','HETATM'):
            if len(line)<54:raise ValueError('Incomplete PDB atom.')
            key=(line[21:27],line[17:20],record)
            if key!=prev:
                ri+=1
                prev=key
            if start-1<=ri<=end+1:
                records.setdefault(ri,[]).append(line)
    if start-1 not in records or end+1 not in records:
        raise ValueError('Both fixed loop anchors must be present.')
    chain=records[start][0][21]
    span=set()
    serials={}
    anchors=[]
    for i,atoms in records.items():
        res=atoms[0][17:20]
        addr=atoms[0][21:27]
        if addr in span or addr[0]!=chain or res not in SIDE or atoms[0][:6]!='ATOM  ':
            raise ValueError('Require one continuous chain of standard amino acids.')
        span.add(addr)
        names={}
        moving=start<=i<=end
        for line in atoms:
            name=line[12:16].strip()
            if (not name or name in names or line[16].strip() or float(line[54:60].strip() or 1)<=0 or
                    (line[76:78].strip() or name[0])!=name[0]):
                raise ValueError('Resolve missing, alternate or unoccupied loop or anchor atoms.')
            names[name]=line
            if moving:
                serials[line[6:11].strip()]=i
        if not BACKBONE<=names.keys():
            raise ValueError('Loop and anchor backbones require N, CA, C and O.')
        if moving:
            planned={a['name'] for a in opts['sites'][i-start]['atoms']}
            if planned!=BACKBONE|SIDE[res] or names.keys()!=planned:
                raise ValueError('Expected complete, matching heavy atoms with no hydrogens in the loop.')
        else:
            anchors.append({k:[float(v[j:j+8]) for j in (30,38,46)] for k,v in names.items() if k in BACKBONE})
    mobile={records[i][0][21:27] for i in range(start,end+1)}
    for line in links:
        if line.startswith('SSBOND'):
            ends=[line[15]+line[17:22],line[29]+line[31:36]]
        elif line.startswith('MODRES'):
            ends=[line[16]+line[18:23]]
        else:
            ends=[line[21:27],line[51:57]]
        if mobile.intersection(ends):
            raise ValueError('Resolve modified or externally linked residues before remodeling.')
    if any((i in serials or j in serials) and serials.get(i)!=serials.get(j) for i,j in external):
        raise ValueError('Resolve explicit cross-residue links before remodeling.')
    return anchors


def inputs(kind,p):
    source,plan=Path(p['peptide']),Path(p['batch'])
    if kind!=TASK or not 0<source.stat().st_size<=12000000 or not 0<plan.stat().st_size<=100000:
        raise ValueError('Choose a PDB up to 12 MB and a loop plan up to 100 kB.')
    raw=source.read_bytes()
    batch=json.loads(plan.read_bytes())
    if not isinstance(batch,dict) or set(batch)!={'digest','settings'} or batch['digest']!=sha(raw):
        raise ValueError('Choose the exact parent PDB used to create the loop plan.')
    opts=settings(batch['settings'])
    parent(raw,opts)
    return raw,opts


def validate(kind,p):
    inputs(kind,p)


def verify(blob,manifest,parent_raw=None):
    if len(blob)>2_000_000:
        raise ValueError('Unexpected loop result size.')
    data=json.loads(blob)
    opts=settings(manifest['settings'])
    if (not isinstance(data,dict) or set(data)!={'method','units','digest','settings','models'} or
            data['method']!=METHOD or data['units']!='angstrom' or data['digest']!=manifest['digest'] or
            encoded(data['settings'])!=encoded(opts) or not isinstance(data['models'],list) or
            not 1<=len(data['models'])<=opts['keep']):
        raise ValueError('Result does not match this parent or sampling plan.')
    anchors=None
    if parent_raw is not None:
        if sha(parent_raw)!=manifest['digest']:
            raise ValueError('The loop result belongs to a different parent.')
        anchors=parent(parent_raw,opts)
    previous=-math.inf
    traces=[]
    for model in data['models']:
        if (not isinstance(model,dict) or set(model)!={'score','clashes','closure','sites'} or
                not number(model['score']) or model['score']<max(0,previous) or
                type(model['clashes'])!=int or model['clashes']<0 or
                not number(model['closure']) or not 0<=model['closure']<=0.040001 or
                not isinstance(model['sites'],list) or len(model['sites'])!=len(opts['sites'])):
            raise ValueError('Invalid rank, geometry or loop result.')
        previous=model['score']
        carbon=anchors[0]['C'] if anchors else None
        trace=[]
        for site,template in zip(model['sites'],opts['sites']):
            if (not isinstance(site,dict) or set(site)!={'ri','positions'} or type(site['ri'])!=int or
                    site['ri']!=template['ri'] or not isinstance(site['positions'],dict) or
                    set(site['positions'])!={a['name'] for a in template['atoms']}):
                raise ValueError('Model sites or atoms differ from this loop.')
            xyz=site['positions']
            for v in xyz.values():
                if (not isinstance(v,list) or len(v)!=3 or
                        any(not number(c) or not -999.999<=c<=9999.999 for c in v)):
                    raise ValueError('Invalid loop coordinate.')
            if ((carbon is not None and not 1.26<=math.dist(carbon,xyz['N'])<=1.40) or
                    not 1.40<=math.dist(xyz['N'],xyz['CA'])<=1.52 or
                    not 1.46<=math.dist(xyz['CA'],xyz['C'])<=1.59 or
                    not 1.17<=math.dist(xyz['C'],xyz['O'])<=1.29):
                raise ValueError('Broken peptide backbone in predicted model.')
            # This model preserves every internal distance within the rigid
            # side chain (including CA), even when rotating chi1.
            rigid={a['name']:[a[k] for k in 'xyz'] for a in template['atoms']
                   if a['name'] not in ('N','C','O')}
            for a,b in combinations(rigid,2):
                if abs(math.dist(xyz[a],xyz[b])-math.dist(rigid[a],rigid[b]))>.01:
                    raise ValueError('Distorted side chain in predicted model.')
            carbon=xyz['C']
            trace.append(xyz['CA'])
        if anchors and not 1.26<=math.dist(carbon,anchors[1]['N'])<=1.40:
            raise ValueError('Loop does not meet its fixed anchor.')
        for other in traces:
            if sum(math.dist(a,b)**2 for a,b in zip(trace,other))<.24999*len(trace):
                raise ValueError('Duplicate backbone in loop ensemble.')
        traces.append(trace)
    return data


def run(kind,p,out):
    from studio_loop_model import predict
    raw,opts=inputs(kind,p)
    def progress(pct,message):
        print(f'PROGRESS {pct} {message}',flush=True)
    progress(1,'Reading frozen parent and masking the selected loop')
    models=predict(raw,opts,progress)
    digest=sha(raw)
    result=encoded(dict(method=METHOD,units='angstrom',digest=digest,settings=opts,models=models))
    verify(result,dict(digest=digest,settings=opts),raw)
    (out/'design-result.json').write_bytes(result)
    with (out/'loops.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['rank','geometry_score','closure_A','clash_pairs','start_index','end_index',
                         'seed','attempts','requested_models','parent_sha256'])
        for rank,r in enumerate(models,1):
            writer.writerow([rank,r['score'],r['closure'],r['clashes'],opts['sites'][0]['ri'],
                             opts['sites'][-1]['ri'],opts['seed'],opts['attempts'],opts['keep'],digest])
    (out/'report.txt').write_text(
        f"Retained {len(models)} of {opts['keep']} requested loop models from {opts['attempts']} trials.\n"
        f"Fixed anchors, {len(opts['sites'])} modeled residues, seed {opts['seed']}.\n"
        "Ranked by geometric and steric penalties. Lower scores are preferred within this ensemble.\n"
        "Coordinates in design-result.json use angstroms and zero-based parent residue indices.\n"
        "These are candidate conformations. Neither the scores nor closure errors estimate binding affinity or experimental accuracy.\n",
        encoding='utf8')
    progress(100,'Loop ensemble saved')

"""Build the assay and geometry examples from published aggregate measurements and the frozen panel."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import pdist
import studio_recovery as frozen

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'comparison-study'
ARTICLE='https://pmc.ncbi.nlm.nih.gov/articles/PMC5397608/'
PDB='https://github.com/dave-arata/peptide-studio-compute-scheduler/tree/main/recovery-study'


def measured():
    stability,energy=[json.loads((WORK/(name+'.json')).read_bytes()) for name in ['stability','energy']]
    # Authors' thermal classes from Table 4. One WT record per target antibody.
    scores=[(2,377,1),(3,71,0),(4,51,0),(5,321,1),(7,681,1),(8,50,0),(9,93,1),(10,71,0),(11,4,0)]
    agg=dict(kind='aggregation',endpoint='Thermal aggregation class',unit='0/1',tolerance=0.5,
             reference=ARTICLE,source='van der Kant et al., Table 4. Wild types only. Class 1 is high aggregation propensity under thermal stress.',
             method='Illustrative rule on published Solubis scores ≥100 against an always-low baseline. Retrospective study. Antibodies 1 and 6 were excluded by the authors.',
             cases=[dict(id='mAb'+str(i),family='mAb'+str(i),predicted=int(s>=100),observed=y,baseline=0) for i,s,y in scores])
    binding=dict(kind='binding',endpoint='Change in binding Kd vs wild type',unit='nM',tolerance=1,reference=ARTICLE,
                 source='van der Kant et al., Table 2. Thermophoresis changes relative to 3.7 nM WT. Single antibody series.',
                 method='Cross-assay check. SPR change from 4.22 nM WT predicts thermophoresis change. Zero-change baseline. No simulated affinity. Non-binders have no numeric Kd.',
                 cases=[])
    for i,mst,spr in [('SL50K',8.3,7.88),('SL50D',4.4,4.68),('SL52R',3.2,2.86),('VH100R',None,None),
                      ('FH101P',None,None),('SL50K SH21R SH85R',57.1,None),('SL50K FH101P',None,None),
                      ('SL50K SH21R SH85R FH101P',None,None),('SL52R FH101P',None,None),('SL52R SH21R SH85R FH101P',None,None)]:
        binding['cases'].append(dict(id=i,family='mAb2',observed=round(mst-3.7,4) if mst else None,
            predicted=round(spr-4.22,4) if spr else None,baseline=0,
            reason='Non-binder by thermophoresis' if not mst else 'SPR unavailable' if not spr else ''))
    return [stability,energy,agg,binding]


def fingerprint(xyz):
    return np.quantile(pdist(list(xyz.values())),np.linspace(.05,.95,19))


def compare_geometry(audit):
    p=frozen.plan()
    src=frozen.dataset(p)
    ref=frozen.dataset(p,True)
    pocket=dict(endpoint='Pocket center within 4 Å',kind='pocket',unit='binary',reference=PDB,tolerance=.5,
                source='Designer cavity search on unbound chains. Each family is a receptor. Four Å is an internal center-distance cutoff.',
                method='Predict only cavity 1 as the deposited site. Compare up to five centers with the receptor-aligned ligand centroid. Baseline calls none. Other cavities could bind other ligands.',cases=[])
    shapes=dict(endpoint='Scaffold shape retrieval',kind='scaffold',unit='binary',reference=PDB,tolerance=.5,
                source='Four CCD ideal conformers against PDB heavy-atom shapes. Held out by receptor. All conformers are available as reference choices.',
                method='Compare 19 pair-distance quantiles without atom names. A match requires mean absolute difference ≤0.5 Å. Baseline rejects every match. Identity checks retrieval, not activity.',cases=[])
    for c in audit['rows']:
        if c['track']!='ligand':
            continue
        code=c['code']
        labels=dict(family=code,split=c['split'])
        distances=c['pocket']['distances']
        for j,d in enumerate(distances):
            pocket['cases'].append(dict(id=code+' cavity '+str(j+1),**labels,observed=int(d<=4),predicted=int(j==0),baseline=0))
        if not any(d<=4 for d in distances):
            pocket['cases'].append(dict(id=code+' missed site',**labels,observed=1,predicted=0,baseline=0))
        query=fingerprint(ref[code]['ligand'])
        for other in p['cases']:
            if other['track']=='ligand':
                target=other['code']
                delta=float(np.abs(query-fingerprint(src[target]['ligand'])).mean())
                shapes['cases'].append(dict(id=code+' · '+other['inputs'][1],**labels,observed=int(code==target),
                                            predicted=int(delta<=.5),baseline=0))
    return [pocket,shapes]


def calibration(audit):
    # One forecast per track using ONLY its development cases, with a Beta(1,1) prior.
    panel=dict(endpoint='Top pose within 2 Å',kind='recovery',unit='binary',tolerance=.5,reference=PDB,
        source='Exploratory replay of the previously assessed structures. Each complex is one family. Seeds share its coordinates.',
        method='Development hit rate with one pseudo-hit and one pseudo-miss per track. Predict the majority class. Confidence is its probability. Baseline always predicts a miss.',
        cases=[])
    for track in ['antibody','ligand']:
        rows=[r for r in audit['rows'] if r['track']==track]
        dev=[a['revised'] for r in rows if r['split']=='development' for a in r['attempts']]
        p=(1+sum(not t['reason'] and t['first']<=2 for t in dev))/(len(dev)+2)
        for r in rows:
            for a in r['attempts']:
                t=a['revised']
                panel['cases'].append(dict(id=r['code']+' · '+str(a['seed']),family=r['code'],split=r['split'],
                     predicted=int(p>.5),observed=int(t['first']<=2) if not t['reason'] else None,
                     confidence=max(p,1-p),baseline=0,reason=t['reason']))
    return panel


def build(audit):
    return dict(version=1,panels=measured()+compare_geometry(audit)+[calibration(audit)])


if __name__=='__main__':
    report=build(json.loads((WORK/'docking-audit-reference.json').read_bytes()))
    print(json.dumps(report,allow_nan=False,ensure_ascii=False,indent=2))

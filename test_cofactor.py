"""Validation fixture. Two short 1HCK fragments with artificial termini, one modeled magnesium."""
from pathlib import Path
import json
import sys
import unittest
import tempfile
import studio_cofactor as cof
import studio_topology as top

FIXTURE=Path(__file__).with_name('atp-fragment.pdb')
RAW=FIXTURE.read_text()
ADP_FIXTURE=FIXTURE.with_name('adp-fragment.pdb')
ADP=ADP_FIXTURE.read_text()


def mapped(raw):
    result=[]
    for (chain,n,ic,res,name,element),line in top.atoms(raw):
        key=[chain,n,ic,line.startswith('HETATM'),0,name,element,'',0]
        result.append(dict(key=json.dumps(key),serial=int(line[6:11]),position=top._point(line)))
    return result


class CofactorTest(unittest.TestCase):
    def test_synthetic_adp_and_preset_boundaries(self):
        data=cof.parse(ADP,cof.ADP)
        self.assertEqual(len(data['nuc']),27)
        self.assertEqual(len(data['coord']),5)
        self.assertEqual(len(data['shell']),1)
        self.assertEqual(data['preset']['charge'],-3)
        self.assertEqual(data['preset']['negative'],{'O2A','O2B','O3B'})
        self.assertNotIn('PG',data['nuc'])
        self.assertIn('PB-O3B',data['preset']['bonds'])
        top.match_map(list(top.atoms(ADP)),mapped(ADP))
        for source,scope in ((RAW,cof.ADP),(ADP,cof.SCOPE),(ADP,'@XYZ'),
                             (ADP.replace(' O3B ADP',' O3G ADP'),cof.ADP),
                             (ADP.replace(' 98.111',' 96.111'),cof.ADP)):
            with self.assertRaises(ValueError):
                cof.parse(source,scope)

    def test_adp_formal_charge(self):
        def annotate(names):
            return '\n'.join(l[:78]+'1-' if l[12:16].strip() in names else l
                             for l in ADP.splitlines())+'\n'
        cof.parse(annotate({'O2A','O2B','O3B'}),cof.ADP)
        for bad in [{'O2A','O2B'}, {'O2A','O2B','O3A'}, {'O2A','O2B','O3B','PB'}]:
            with self.assertRaisesRegex(ValueError,'charge'):
                cof.parse(annotate(bad),cof.ADP)

    def test_adp_without_metal(self):
        raw='\n'.join(l for l in ADP.splitlines() if not l.startswith(('CONECT','LINK  '))
                      and not (l.startswith('HETATM') and l[17:20].strip()=='MG'))+'\n'
        data=cof.parse(raw,cof.ADP)
        self.assertEqual(len(data['nuc']),27)
        self.assertIsNone(data['mg'])
        self.assertFalse(data['coord'])
        self.assertFalse(data['shell'])

    def test_metal_review_blocks_lost_overlapping_or_unsupported_neighbors(self):
        data=cof.parse(ADP,cof.ADP)
        retained={i:i for i in data['selected']}
        baseline=dict(template='CHARMM36 ADP3-',charge=-3,bondOrders=data['preset']['bonds'],waters=1,
                      mapping=list(retained.items()),magnesium=data['mg'])
        def review(displacement=None,additional=None):
            donors=[dict(label=cof._label(data['rows'][i][0]),particle=i,input_A=d,minimized_A=2.)
                    for i,d in data['coord'].items()]
            if displacement is not None:donors[0]['minimized_A']=displacement
            extra=[dict(particle=500+i,minimized_A=2.,element=el) for i,el in enumerate(additional or [])]
            record=dict(baseline,coordination=donors,coordinationAdded=extra)
            info=dict(ok=True,issues=[],summary='',excluded=len(retained))
            model=dict(nprotein=min(retained),atoms=1000,complex=dict(cofactor=record))
            mapping=[[i,None,'excluded'] if i in retained else [i,i,'matched'] for i in range(len(data['rows']))]
            cof.review(ADP,model,mapping,info,cof.ADP)
            return info['ok']
        self.assertTrue(review())
        self.assertTrue(review(additional=['O']))
        self.assertFalse(review(displacement=1.6))
        self.assertFalse(review(displacement=2.6))
        self.assertFalse(review(additional=['N']))
        self.assertFalse(review(additional=['O','O']))
        with self.assertRaises(ValueError):
            review(displacement=float('nan'))

    def test_fragment_and_metal_shell(self):
        result=cof.parse(RAW)
        self.assertEqual(len(result['coord']),6)
        self.assertEqual(len(result['nuc']),31)
        self.assertEqual(len(result['shell']),1)
        self.assertNotIn('HETATM',result['raw'])
        self.assertNotIn('CONECT',result['raw'])
        top.match_map(list(top.atoms(RAW)),mapped(RAW))

    def test_reject_uncertain_identity(self):
        for bad in [RAW.replace(' 1.00 32.40',' 0.60 32.40'),RAW.replace(' PG  ATP',' PN  ATP'),
                    RAW.replace('END\n','CONECT 2373 1132\nEND\n'),RAW.replace('MG\n','MG1+\n'),
                    RAW.replace(' 98.899',' 78.899'),RAW.replace('ATP A 400','XYZ A 400')]:
            self.assertNotEqual(bad,RAW)
            with self.assertRaises(ValueError):
                cof.parse(bad)

    def test_ordinary_assembly_still_rejects(self):
        with self.assertRaisesRegex(ValueError,'heterogens'):
            top.validate_complex(RAW)

    def test_atp_without_metal(self):
        raw='\n'.join(l for l in RAW.splitlines() if not l.startswith(('CONECT','LINK  '))
                      and not (l.startswith('HETATM') and l[17:20].strip()=='MG'))+'\n'
        data=cof.parse(raw)
        self.assertEqual(len(data['nuc']),31)
        self.assertIsNone(data['mg'])
        self.assertFalse(data['coord'])
        self.assertFalse(data['shell'])


def real(fixture,scope):
    import studio_dynamics as md
    import numpy as np
    box=np.array([[2.,0.,0.],[0.,2.,0.],[.5,.5,2.]])
    distances=cof._distances(np.array([[0.,0.,0.],[.5,.5,1.8]]),0,box)
    assert abs(distances[1]-2)<1e-8
    raw=fixture.read_text()
    data=cof.parse(raw,scope)
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)/'preparation'
        md.run(md.PREP,dict(chain=scope,peptide=str(fixture.resolve()),platform='CPU',threads=1,
                          iterations=100,salt=0,padding=1.,box='cube'),folder)
        result=top.review(folder,dict(settings=dict(chain=scope),atoms=mapped(raw)),top.sha(fixture.read_bytes()),'test')
        report=result['topology']
        print(report['summary'])
        record=report['interface']['cofactor']
        print(record['parameters'],record['coordination'])
        assert report['ok'] and report['excluded']==0,report['issues']
        assert len(record['mapping'])==len(data['selected']) and len(record['hydrogens'])==12
        assert record['charge']==(-4 if scope==cof.SCOPE else -3)
        assert record['phosphateCharges']['O3B']==(-.86 if scope==cof.SCOPE else -.9)
        assert len(record['coordination'])==len(data['coord'])
        assert all(1.65<=v['minimized_A']<=2.55 for v in record['coordination'])
        assert 'coordinationAdded' in record
        assert all(record['parameters'].values())


if __name__=='__main__':
    if sys.argv[1:]==['--openmm']:
        real(FIXTURE,cof.SCOPE)
        real(ADP_FIXTURE,cof.ADP)
    else:unittest.main()

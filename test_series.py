"""RDKit search and local worker regression fixtures. No live jobs or network."""
import csv
import gzip
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

if importlib.util.find_spec('rdkit'):
    from rdkit import Chem,rdBase
    if not importlib.util.find_spec('studio_series'):
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'designer'/'compute-engine'))
    import studio_series as series


@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Optional RDKit environment required')
class Series(unittest.TestCase):
    def setUp(self):
        self.log=rdBase.BlockLogs()
        self.addCleanup(self.log.__exit__,None,None,None)
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.src=self.root/'source.csv'
        self.src.write_text('id,smiles\np,Oc1ccccc1\nt,Cc1ccccc1\na,C[C@H](O)Cl\nb,C[C@@H](O)Cl\nx,invalid\n')
        cache=patch.object(series,'CACHE',self.root/'cache')
        cache.start()
        self.addCleanup(cache.stop)

    def preview(self,texts=None,**kwargs):
        texts=texts or ['Oc1ccccc1','Cc1ccccc1','C[C@H](O)Cl','C[C@@H](O)Cl','invalid']
        result=series.handle(dict(records=[dict(id='x'+str(i),text=t) for i,t in enumerate(texts)],**kwargs))
        return json.loads(json.dumps(result,allow_nan=False))

    def job(self,**opts):
        out=self.root/'results'
        series.run('library_search',dict({'file':str(self.src)},**opts),out)
        with (out/'results.csv').open(encoding='utf8',newline='') as f:rows=list(csv.DictReader(f))
        return rows,json.loads((out/'summary.json').read_text(encoding='utf8'))

    def test_registry_filters_and_scaffolds(self):
        names={item['name'] for item in series.handle(dict(op='registry'))['descriptors']}
        self.assertTrue({'Formula','MolWt','TPSA','ExactMolWt','qed','SPS','MolMR','NumRotatableBonds'}<=names)
        result=self.preview(descriptors=['Formula','MolLogP','qed'],filters=[dict(name='MolWt',min=90,max=93)])
        self.assertEqual([r['id'] for r in result['rows']],['x1'])
        self.assertEqual(result['rows'][0]['properties']['Formula'],'C7H8')
        self.assertEqual(result['rows'][0]['scaffold'],'c1ccccc1')
        self.assertTrue(result['network']['nodes'])
        self.assertEqual(result['invalid'],1)
        self.assertEqual(self.preview(['CC'])['rows'][0]['scaffold'],'')

    def test_indexed_matches_exhaustive_and_empty(self):
        for query,ids in [('c1ccccc1',['x0','x1']),('[O,N]',['x0','x2','x3']),('[#6;$([#6]Cl)]',['x2','x3']),('[Si]',[])]:
            scenarios=[]
            for indexed in (False,True):
                r=self.preview(mode='substructure',query=query,indexed=indexed)
                self.assertEqual(r['indexed'],indexed)
                self.assertFalse(r['limited'])
                self.assertEqual([t['id'] for t in r['rows']],ids)
                scenarios.append([t['matches'] for t in r['rows']])
            self.assertEqual(*scenarios)

    def test_stereo_superstructure_and_exclusion(self):
        query='C[C@H](O)Cl'
        self.assertEqual(self.preview(mode='exact',query=query)['count'],1)
        self.assertEqual(self.preview(mode='exact',query=query,chirality=False)['count'],2)
        self.assertEqual(self.preview(['CC','CO','CN'],mode='superstructure',query='CCO')['count'],2)
        self.assertEqual(self.preview(mode='substructure',query='O',exclude='Cl')['count'],1)
        self.assertTrue(self.preview(mode='substructure',query='CO',tautomer=True)['count'])

    def test_molblock_query_after_scheduler_whitespace_trim(self):
        mol=Chem.MolFromSmiles('Oc1ccccc1')
        for text in [Chem.MolToMolBlock(mol),Chem.SDWriter.GetText(mol),Chem.MolToMolBlock(mol,forceV3000=True)]:
            result=self.preview(mode='substructure',query=text.strip())
            self.assertEqual([r['id'] for r in result['rows']],['x0'])
            self.assertEqual(self.job(mode='substructure',query=text.strip())[1]['count'],1)

    def test_all_fingerprints_and_distances(self):
        for i,finger in enumerate(series.FPS):
            metric=series.METRICS[i%4]
            a=self.preview(mode='similarity',query='Oc1ccccc1',fingerprint=finger,metric=metric,counts=True,threshold=0)
            self.assertEqual(a['rows'][0]['id'],'x0')
            self.assertAlmostEqual(a['rows'][0]['score'],1)
            self.assertEqual(a['matrix'][0][0],1)
            self.assertTrue(all(0<=s<=1 for row in a['matrix'] for s in row))
            self.assertIn('<svg',a['rows'][0]['svg'])
            self.assertTrue(a['rows'][0]['sdf'])
            if not i:
                self.assertTrue(a['rows'][0]['bitAtoms'])
                self.assertTrue(a['rows'][0]['shared'])

    def test_outliers_and_repeated_vectors_preserve_ids(self):
        rows=self.preview(['CCO','CCO','c1ccccc1'],pick='MaxMin',size=2,cutoff=.1)['rows']
        self.assertEqual([r['sameVector'] for r in rows],[True,True,False])
        self.assertEqual([r['outlier'] for r in rows],[False,False,True])
        self.assertEqual(rows[0]['neighborDistance'],0)
        self.assertNotEqual(rows[0]['id'],rows[1]['id'])
        self.assertNotIn('outlier',self.preview(['CCO'])['rows'][0])

    def test_selection_methods_and_common_core(self):
        for method in series.PICK[1:]:
            if method=='Hierarchical' and not importlib.util.find_spec('scipy'):continue
            a=self.preview(pick=method,size=2,seed=13)
            self.assertTrue(1<=len(a['selected'])<=2)
            self.assertEqual(a['selected'],self.preview(pick=method,size=2,seed=13)['selected'])
            self.assertTrue(all(row['cluster']>=1 for row in a['rows']))
            self.assertEqual(a['sdf'].count('$$$$'),len(a['selected']))
        a=self.preview(op='common')
        for k in ('fmcs','rascal'):self.assertEqual(a['common'][k]['atoms'],6)
        self.assertEqual(len(a['rows'][1]['coreMatch']),6)

    def test_common_maps_the_chosen_correspondence_and_rejects_stale_choices(self):
        pair=['Fc1ccccc1','Clc1ccccc1']
        first=self.preview(pair,op='common')
        options=first['common']['mappings']
        self.assertGreater(len(options),1)
        self.assertLessEqual(len(options),16)
        self.assertEqual(options[0],first['common']['mapping'])
        pairs={tuple(sorted(zip(m['left'],m['right']))) for m in options}
        self.assertEqual(len(pairs),len(options))
        alt=options[-1]
        pinned=self.preview(pair,op='common',mapping=alt)
        self.assertEqual(pinned['common']['mapping'],alt)
        for row,side in zip(pinned['rows'],('left','right')):
            self.assertEqual(row['match'],alt[side])
            self.assertEqual(row['coreMatch'],alt[side])
        self.assertNotEqual(pinned['rows'][1]['svg'],first['rows'][1]['svg'])
        for bad in [dict(left=[1],right=[100]),dict(left=[True],right=[2]),dict(other=[])]:
            with self.assertRaisesRegex(ValueError,'mapping'):
                self.preview(pair,op='common',mapping=bad)
        with self.assertRaisesRegex(ValueError,'mapping'):
            self.preview(['CCN','CCO'],op='common',mapping=alt)

    def test_exact_atom_mask_deltas_and_colliding_bits(self):
        # Zero-radius Morgan yields one shared feature for equivalent methyls.
        # Masking one atom leaves its counterpart's feature active in bit mode.
        a=self.preview(['CC'],op='contributions',query='CC',radius=0)
        self.assertEqual(a['score'],1)
        self.assertEqual([r['delta'] for r in a['contributions']],[0,0])
        b=self.preview(['CC'],op='contributions',query='CC',radius=0,counts=True)
        self.assertEqual([r['delta'] for r in b['contributions']],[.5,.5])
        self.assertEqual([r['masked'] for r in b['contributions']],[.5,.5])
        self.assertIn('<svg',b['svg'])
        args=dict(query='COc1ccccc1',fingerprint='Feature Morgan',alpha=.1,beta=.9)
        for metric in series.METRICS:
            hit=['Fc1ccccc1']
            baseline=self.preview(hit,mode='similarity',metric=metric,threshold=0,**args)['rows'][0]
            self.assertNotIn('contributions',baseline)
            result=self.preview(hit,op='contributions',metric=metric,**args)
            self.assertAlmostEqual(result['score'],baseline['score'])
            self.assertEqual(len(result['contributions']),7)
            for i,row in enumerate(result['contributions']):
                self.assertEqual(row['atom'],i)
                self.assertAlmostEqual(row['delta'],baseline['score']-row['masked'])

    def test_contributions_limits_and_single_hit(self):
        for texts,kwargs in [(['C'],dict(fingerprint='MACCS',query='C')),
                             (['C','O'],dict(query='CO')),(['C'*129],dict(query='CC')),(['C'],dict(query=''))]:
            with self.assertRaises(ValueError):
                self.preview(texts,op='contributions',**kwargs)

    def test_invalid_requests(self):
        for args in [dict(mode='exact'),dict(mode='substructure',query='['),dict(exclude='['),
                     dict(mode='similarity',query='CC',threshold=2),dict(descriptors=['bogus']),
                     dict(filters=[{'name':'TPSA','min':3,'max':1}]),dict(texts=['CC']*65)]:
            with self.assertRaises(ValueError):self.preview(**args)

    def test_limit_and_simulated_timeout_are_not_empty(self):
        r=self.preview(limit=2)
        self.assertEqual((r['count'],r['limited'],len(r['rows'])),(4,True,2))
        with patch.object(series.time,'monotonic',side_effect=[0,20]):
            result=self.preview(timeout=1)
        self.assertTrue(result['limited'] and result['timedOut'] and result['warnings'])

    def test_cached_index_and_stable_ids(self):
        opts=dict(mode='substructure',query='O',cache=True)
        a,x=self.job(**opts)
        b,y=self.job(**opts)
        self.assertEqual(a,b)
        self.assertFalse(x['cacheHit'])
        self.assertTrue(y['cacheHit'])
        self.assertEqual([r['id'] for r in a],['R00000001','R00000003','R00000004'])
        self.assertEqual([r['source_id'] for r in a],['p','a','b'])
        self.assertFalse(self.job(**opts,radius=1)[1]['cacheHit'])
        self.assertTrue(self.job(**opts)[1]['cacheHit'])
        for file in series.CACHE.glob('*.jsonl'):file.write_text('bad')
        self.assertFalse(self.job(**opts)[1]['cacheHit'])
        self.src.write_text('id,smiles\np,CO\n')
        self.assertFalse(self.job(**opts)[1]['cacheHit'])

    def test_streaming_over_batch_boundary_and_reimport(self):
        path=self.root/'molecules.csv.gz'
        with gzip.open(path,'wt',encoding='utf8') as f:
            f.write('source,molecule\n'+'a,CC\n'*128+'b,OC\n')
        a,r=self.job(file=str(path),smiles_column='molecule',id_column='source',query='CO',mode='exact')
        self.assertEqual(a[0]['source_record'],'129')
        self.assertFalse(series.CACHE.exists())
        selected=self.root/'results'/'selected.sdf'
        series.run('library_search',dict(file=str(selected)),self.root/'second')
        self.assertEqual(json.loads((self.root/'second'/'summary.json').read_text())['count'],1)
        with self.assertRaises(ValueError):self.job(file=str(selected))


if __name__=='__main__':
    unittest.main()


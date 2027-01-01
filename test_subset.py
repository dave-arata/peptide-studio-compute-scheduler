"""Reviewed subset handoff, manifest and downstream library checks. Isolated files only."""
import csv
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

if importlib.util.find_spec('rdkit'):
    from rdkit import Chem, rdBase
    if not importlib.util.find_spec('studio_subset'):
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'designer'/'compute-engine'))
    import studio_artifacts
    import studio_library
    from studio_subset import prepare_selection, store_selection


@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Optional docking environment required')
class Subset(unittest.TestCase):
    def setUp(self):
        log=rdBase.BlockLogs()
        self.addCleanup(log.__exit__,None,None,None)
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home=Path(temp.name)/'queue'
        self.settings=dict(fingerprint='Morgan',metric='Tanimoto',seed=42,pick='MaxMin')
        self.rows=[dict(id='input-9',text='C[C@H](O)Cl',source='Collection · row 9'),
                   dict(id='input-3',text='C[C@@H](O)Cl',source='Collection · row 3'),
                   dict(id='T2-L1',text='C[C@H](O)Cl',source='Entry 2 · local')]

    def handoff(self,rows=None):
        prepared=prepare_selection(dict(records=rows if rows is not None else self.rows))
        return store_selection(self.home,prepared,self.settings)

    def test_chemistry_request_isolated_and_manifest_reconciled(self):
        q=SimpleNamespace(HOME=self.home,PY=dict(dock=Path(sys.executable)))
        params=dict(records=self.rows,settings=self.settings,file=str(self.home.parent/'ignored.sdf'))
        result=studio_artifacts.local_request(q,dict(op='seriesSubset',params=params))
        file,info=Path(result['file']),Path(result['manifest'])
        self.assertEqual(file.parent.parent,self.home/'inputs'/'series')
        self.assertEqual(info.parent,file.parent)
        self.assertFalse((self.home.parent/'ignored.sdf').exists())
        self.assertEqual(result['count'],3)
        self.assertEqual({f.name for f in self.home.iterdir()},{'inputs'})
        self.assertEqual({f.name for f in file.parent.iterdir()},{'selection.sdf','selection.json'})
        manifest=json.loads(info.read_text(encoding='utf8'))
        self.assertEqual(manifest['format'],'peptide-studio/series-subset-1')
        self.assertEqual(manifest['rdkit'],rdBase.rdkitVersion)
        self.assertEqual(manifest['settings'],self.settings)
        self.assertEqual(result['sha256'],manifest['sha256'])
        self.assertEqual(result['sha256'],sha256(file.read_bytes()).hexdigest())
        mols=list(Chem.SDMolSupplier(str(file),removeHs=False))
        self.assertEqual(len(mols),len(manifest['sources']))
        for inp,src,mol in zip(self.rows,manifest['sources'],mols,strict=True):
            self.assertEqual(src['source'],inp['source'])
            self.assertEqual(src['id'],inp['id'])
            self.assertEqual(src['input_sha256'],sha256(inp['text'].encode()).hexdigest())
            self.assertEqual(mol.GetProp('_Name'),inp['id'])
            self.assertEqual(Chem.MolToSmiles(mol),src['smiles'])
            self.assertEqual(src['smiles'],Chem.MolToSmiles(Chem.MolFromSmiles(inp['text'])))

    def test_generated_stage_import_preserves_repeats_and_stereo(self):
        result=self.handoff()
        out=self.home.parent/'library'
        params=dict(file=result['file'],mode='SDF file',unique=False,registration='Canonical structure',
                    invalid='Stop',batch_size=250,prefix='MOL')
        studio_library.run('library_build',params,out)
        with (out/'compounds.csv').open(encoding='utf8',newline='') as f:
            imported=list(csv.DictReader(f))
        self.assertEqual([row['id'] for row in imported],[r['id'] for r in self.rows])
        self.assertNotEqual(imported[0]['smiles'],imported[1]['smiles'])
        self.assertEqual(imported[0]['smiles'],imported[2]['smiles'])
        summary=json.loads((out/'summary.json').read_text(encoding='utf8'))
        self.assertEqual(summary['input_sha256'],result['sha256'])
        self.assertEqual(summary['records'],3)
        self.assertEqual(summary['accepted'],3)
        self.assertEqual(summary['registration']['groups'],2)

    def test_sdf_properties_old_name_charge_isotope_and_enhanced_groups(self):
        molecule=Chem.MolFromSmiles('[13CH3][C@H](O)[NH3+] |&1:1|')
        molecule.SetProp('_Name','Original source')
        molecule.SetProp('plate_id','A-007')
        sdf=Chem.SDWriter.GetText(molecule,force_v3000=True)
        # A split SDF file in the preview no longer has its final delimiter.
        result=self.handoff([dict(id='T1-L5',text=sdf.split('$$$$')[0])])
        mol=next(iter(Chem.SDMolSupplier(result['file'],removeHs=False)))
        self.assertEqual(mol.GetProp('_Name'),'T1-L5')
        self.assertEqual(mol.GetProp('plate_id'),'A-007')
        self.assertEqual(Chem.GetFormalCharge(mol),1)
        self.assertEqual(mol.GetAtomWithIdx(0).GetIsotope(),13)
        self.assertEqual(len(mol.GetStereoGroups()),1)
        src=json.loads(Path(result['manifest']).read_text(encoding='utf8'))['sources'][0]
        self.assertEqual(src['original_name'],'Original source')

    def test_distinct_destinations_and_reproducible_hash(self):
        a=self.handoff()
        b=self.handoff()
        self.assertNotEqual(a['file'],b['file'])
        self.assertEqual(a['sha256'],b['sha256'])
        self.assertEqual(Path(a['manifest']).read_bytes(),Path(b['manifest']).read_bytes())

    def test_invalid_inputs_do_not_leave_files(self):
        for rows in [None,[],self.rows*22,[self.rows[0],self.rows[0]],*[[
            self.rows[0],dict(id=label,text='CC')] for label in ('','x\nbad','a$$$$b','\x00','y'*81)],
            [dict(id='R1',text='bad!')],[dict(id='R1',text='C\nCC')]]:
            with self.subTest(rows=repr(rows)[:80]),self.assertRaises(ValueError):
                prepared=prepare_selection(dict(records=rows))
                store_selection(self.home,prepared,self.settings)
        self.assertFalse(self.home.exists())

    def test_invalid_settings_size_limits_and_rollback(self):
        prepared=prepare_selection(dict(records=self.rows))
        for bad in ([],{'query':'x'*2500001},{'threshold':float('nan')}):
            with self.assertRaises(ValueError):
                store_selection(self.home,prepared,bad)
        for data in ('','x'*16000001):
            with self.assertRaises(ValueError):
                store_selection(self.home,dict(prepared,text=data),{})
        with patch.object(Path,'read_bytes',return_value=b'changed'),self.assertRaisesRegex(ValueError,'verification'):
            store_selection(self.home,prepared,self.settings)
        self.assertEqual(list((self.home/'inputs'/'series').glob('subset-*')),[])

    def test_maximum_size(self):
        rows=[dict(id='row-'+str(i),text='CCO') for i in range(64)]
        result=self.handoff(rows)
        self.assertEqual(result['count'],64)
        self.assertEqual(Path(result['file']).read_bytes().count(b'$$$$'),64)

    def test_reject_missing_fields_unsafe_titles_and_query_graphs(self):
        for row in (None,42,{},dict(text='CO'),dict(id='CO'),dict(id='CO',text=123),
                    dict(id='wildcard',text='C[*:1]'),
                    dict(id='query',text=Chem.MolToMolBlock(Chem.MolFromSmarts('[N,O]C')))):
            with self.subTest(row=row),self.assertRaises(ValueError):
                self.handoff([row])
        for title in (None,7,'=A1','+1','-2','@task',' abc','abc ','\u200babc'):
            with self.subTest(title=title),self.assertRaises(ValueError):
                self.handoff([dict(id=title,text='CCO')])
        self.assertFalse(self.home.exists())


if __name__=='__main__':
    unittest.main()


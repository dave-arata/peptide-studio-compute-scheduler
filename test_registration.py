"""Offline tests for the optional registration report and pre-0.37 checkpoints."""
import csv
import importlib.util
import json
from hashlib import sha256
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_library as lib


@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Optional docking runtime required.')
class Registration(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.out=self.root/'out'
        self.path=self.root/'sample.csv'
        self.path.write_text('id,smiles,reading\na,C[C@H](O)F,2\nb,C[C@@H](O)F,3\n'
                             'c,C[C@H](O)F,4\nbad,not-a-molecule,8\nz,CO,9\n',encoding='utf8')
        self.p=dict(file=str(self.path),mode='SMILES table',invalid='Quarantine',
                    registration='Ignore stereochemistry',keep_columns=True,batch_size=2)

    def read(self,out=None):
        with ((out or self.out)/lib.REGISTRATION).open(encoding='utf8',newline='') as f:
            return list(csv.DictReader(f))

    def test_grouping_keeps_each_source_measurement(self):
        lib.run('library_build',self.p,self.out)
        rows=self.read()
        self.assertEqual([r['id'] for r in rows],['a','b','c','bad','z'])
        self.assertEqual([r['status'] for r in rows],['accepted','accepted','duplicate','invalid','accepted'])
        self.assertEqual([r['group_id'] for r in rows],['G000001']*3+['','G000005'])
        self.assertEqual([r['group_size'] for r in rows],['3','3','3','0','1'])
        self.assertNotEqual(rows[0]['inchikey'],rows[1]['inchikey'])
        self.assertEqual(rows[0]['inchikey'],rows[2]['inchikey'])
        self.assertIn('stereochemistry',rows[0]['reason'])
        self.assertEqual([json.loads(r['source_fields_json'])['reading'] for r in rows],['2','3','4','8','9'])
        summary=json.loads((self.out/'summary.json').read_text())
        self.assertEqual(summary['registration']['groups'],2)
        self.assertEqual(summary['registration']['repeated_groups'],1)
        self.assertEqual(summary['registration']['ungrouped_records'],1)
        self.assertEqual(summary['outputs'][lib.REGISTRATION],sha256((self.out/lib.REGISTRATION).read_bytes()).hexdigest())

    def test_enabled_and_disabled_outputs_do_not_change_duplicate_policy(self):
        lib.run('library_build',self.p,self.out)
        old=self.root/'off'
        lib.run('library_build',dict(self.p,registration='Off'),old)
        self.assertFalse((old/lib.REGISTRATION).exists())
        for file in lib.OUTPUTS[:-1]:
            self.assertEqual((self.out/file).read_bytes(),(old/file).read_bytes())
        default=dict(self.p)
        del default['registration']
        info=lib._identity(lib._options(default),'test')
        self.assertNotIn('registration',info['settings'])
        self.assertEqual(info,lib._identity(lib._options(dict(default,registration='Off')),'test'))
        self.assertNotIn('registration',json.loads((old/'summary.json').read_text()))

    def test_resume_and_reject_policy_drift(self):
        self.out.mkdir()
        (self.out/'pause.request').touch()
        self.assertFalse(lib.library(self.p,self.out))
        self.assertEqual(lib.checkpoint(self.out,self.p)['records'],1)
        for policy in ['Off','Largest fragment']:
            with self.assertRaisesRegex(ValueError,'settings'):
                lib.checkpoint(self.out,dict(self.p,registration=policy))
        (self.out/'pause.request').unlink()
        self.assertTrue(lib.library(self.p,self.out))
        alt=self.root/'clean'
        lib.run('library_build',self.p,alt)
        self.assertEqual(self.read(),self.read(alt))

    def test_all_policies(self):
        from rdkit import Chem
        cases={'Ignore tautomerism':('Oc1ccccn1','O=c1cccc[nH]1'),
               'Ignore stereochemistry':('C[C@H](O)F','C[C@@H](O)F'),
               'Ignore isotopes':('[13CH3]O','CO'),'Largest fragment':('CCO.[Cl-]','CCO'),
               'Uncharged parent':('C[NH3+]','CN'),'Standard InChIKey':('CCO','OCC'),
               'Canonical structure':('[CH3:2]O','CO'),'Registration hash':('CCO','OCC')}
        self.assertEqual(set(cases),set(lib.POLICIES))
        for policy,(a,b) in cases.items():
            with self.subTest(policy=policy):
                first,second=[lib._registration(Chem,Chem.MolFromSmiles(s),policy) for s in (a,b)]
                self.assertTrue(first['key'])
                self.assertEqual(first['key'],second['key'])
        with self.assertRaisesRegex(ValueError,'identity grouping'):
            lib.validate('library_build',dict(self.p,registration='invalid'))

    def test_missing_inchi_and_private_preview(self):
        from rdkit import Chem
        with patch.object(Chem,'MolToInchiKey',side_effect=RuntimeError):
            p=dict(self.p,registration='Standard InChIKey',keep_columns=False)
            lib.run('library_build',p,self.out)
        rows=self.read()
        self.assertTrue(all(not r['group_id'] and r['source_fields_json']=='{}' for r in rows))
        self.assertEqual(rows[0]['status'],'accepted')
        self.assertIn('unavailable',rows[0]['reason'])
        with patch.object(lib,'_registration',side_effect=AssertionError):
            sample=lib.preview(self.p)
        for row in sample['rows']:
            self.assertNotIn('source_fields',row)
            self.assertNotIn('registration',row)

    def test_sdf_properties_even_on_duplicates(self):
        from rdkit import Chem
        mol=Chem.MolFromSmiles('CO')
        p=self.root/'sample.sdf'
        with Chem.SDWriter(str(p)) as output:
            for name,value in [('first','001'),('later','009')]:
                mol.SetProp('_Name',name)
                mol.SetProp('measured',value)
                output.write(mol)
        lib.run('library_build',dict(self.p,mode='SDF file',file=str(p)),self.out)
        rows=self.read()
        self.assertEqual([json.loads(r['source_fields_json']) for r in rows],[dict(measured='001'),dict(measured='009')])
        self.assertEqual([r['status'] for r in rows],['accepted','duplicate'])


if __name__=='__main__':
    unittest.main()

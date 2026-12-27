"""Synthetic PDB tests for the reviewed-site Inspector. No live queue or SSH connection."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_link as link
import studio_pdb
import studio_queue as q
import studio_ssh
import studio_structure as structure
from test_topology import site, pdb, atom_map


ROWS=[site(1,'CA',1,number=42,ins='B'),site(2,'CA',4,number=42,chain='B'),
      site(3,'CA',6,number=42),site(4,'CA',3,chain='',number=-1)]
PDB=pdb(ROWS)


class InspectionTests(unittest.TestCase):
    def setUp(self):
        self.root=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',self.root/'queue'))
        self.enterContext(patch.object(studio_pdb,'CACHE',self.root/'cache'))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.enterContext(patch.object(q,'wake',side_effect=AssertionError('Unexpected dispatch')))
        self.input=self.root/'selected.pdb'
        self.input.write_bytes(PDB.encode())
        self.settings=dict(positions='',radius=4,site='A:42:B')
        self.params=dict(self.settings,peptide=str(self.input),chain='')
        self.req=dict(title='Structure',revision=2,identity='a'*64,digest=link.sha(PDB.encode()),
                      pdb=PDB,atoms=atom_map(ROWS),action='submit',kind='inspect',settings=self.settings)

    def request(self,**changes):
        return link.execute(q,dict(self.req,**changes))

    def contacts(self,out):
        with (out/'contacts.csv').open(newline='') as file:
            return list(csv.reader(file))[1:]

    def test_author_keys_and_all_partner_chains(self):
        structure.run('inspect',self.params,self.root)
        rows=self.contacts(self.root)
        self.assertEqual([['A','42','B','GLY','B','42','','GLY','3.0'],
                          ['A','42','B','GLY','','-1','','GLY','2.0']],rows)
        report=(self.root/'report.txt').read_text(encoding='utf-8')
        self.assertIn('2 contacting residues',report)
        self.assertIn('B:42:  GLY  3.000',report)
        for exact,expected in [(':-1:',['','-1','']),('A:42:',['A','42',''])]:
            structure.run('inspect',dict(self.params,site=exact),self.root)
            rows=self.contacts(self.root)
            self.assertTrue(rows)
            self.assertTrue(all(row[:3]==expected for row in rows))

    def test_empty_site_preserves_legacy_filter(self):
        for use_field in [False,True]:
            params=dict(self.params,positions='42',chain='A',radius=8,site='')
            if not use_field:del params['site']
            structure.run('inspect',params,self.root)
            rows=self.contacts(self.root)
            self.assertEqual(2,len(rows))
            self.assertTrue(all(r[0]==r[4]=='A' for r in rows))

    def test_old_held_jobs_revalidate_without_an_extra_parameter(self):
        # A stored Designer ticket must have the same keys after the catalog upgrade.
        original=dict(self.params,positions='42')
        del original['site']
        validated=q.validate(q.catalog()['inspect'],original)
        self.assertEqual(set(original),set(validated))
        self.assertEqual(validated,q.validate(q.catalog()['inspect'],dict(validated,site='')))

    def test_invalid_missing_and_repeated_residues(self):
        for exact in ['A:42','A:42:BB','AB:42:','A:-1000:','A:01:','A:42: ','A:-0:',None,42]:
            with self.subTest(site=exact),self.assertRaises(ValueError):
                self.request(settings=dict(self.settings,site=exact))
        for changes in [dict(chain='A'),dict(positions='42'),dict(site='B:42:B')]:
            with self.subTest(changes=changes),self.assertRaises(ValueError):
                structure.validate('inspect',dict(self.params,**changes))
        for more in [ROWS[:1], [site(5,'C',0,number=42,ins='B',res='VAL')]]:
            self.input.write_bytes(pdb(ROWS+more).encode())
            with self.assertRaisesRegex(ValueError,'Ambiguous'):
                structure.validate('inspect',self.params)
        self.input.write_bytes((pdb(ROWS[:1])+'ENDMDL\n'+PDB).encode())
        with self.assertRaisesRegex(ValueError,'missing'):
            structure.validate('inspect',dict(self.params,site='B:42:'))
        with self.assertRaisesRegex(ValueError,'Incomplete Designer atom map'):
            self.request(atoms=[])

    def test_specific_retry_never_falls_back_to_another_task(self):
        first=self.request()
        self.assertEqual('Held',first['state'])
        self.assertEqual(first['id'],self.request()['id'])
        with patch.object(q,'wake'):
            q.change('cancel',first['id'])
        second=self.request(target='auto')
        self.assertNotEqual(first['id'],second['id'])
        self.assertEqual('Cancelled',self.request(action='status',taskId=first['id'])['state'])
        self.assertEqual('Held',self.request(action='status',taskId=second['id'])['state'])
        for changes in [dict(revision=1),dict(identity='b'*64),dict(settings=dict(self.settings,site='A:42:')),
                        dict(settings=dict(self.settings,radius=7))]:
            with self.assertRaisesRegex(ValueError,'Linked task'):
                self.request(action='status',taskId=first['id'],**changes)
        with self.assertRaisesRegex(ValueError,'Linked task'):
            self.request(action='status',taskId='c'*32)
        with self.assertRaisesRegex(ValueError,'task ID'):
            self.request(taskId=first['id'])

    def test_reject_cross_site_and_altered_reports(self):
        job=self.request()
        with q.db() as c:
            row=link.one(c,job['id'])
        params=json.loads(row['params'])
        out=q.folder(row)
        out.mkdir(parents=True)
        row=link.before(q,job['id'],params)
        for changes in [dict(site='B:42:'),dict(radius=5)]:
            structure.run('inspect',dict(params,**changes),out)
            with self.assertRaisesRegex(ValueError,'exact residue'):
                link.after(q,row,params,out)
        structure.run('inspect',params,out)
        link.after(q,row,params,out)
        with q.db(True) as c:
            q.setstate(c,job['id'],'Complete','')
        self.assertIn('Exact site A:42:B',self.request(action='status',taskId=job['id'])['report'])
        (out/'report.txt').write_text('different')
        with self.assertRaisesRegex(ValueError,'saved result'):
            self.request(action='status',taskId=job['id'])

    def test_packaged_ssh_worker_matches_local(self):
        folder=self.root/'jobs'/'check'
        folder.mkdir(parents=True)
        req,files=studio_ssh.payload(dict(kind='inspect',params=self.params))
        self.assertEqual(req['params'],dict(self.params,peptide='input.pdb'))
        self.assertEqual({'worker.py','input.pdb','studio_structure.py'},set(files))
        for name,path in files.items():shutil.copyfile(path,folder/name)
        (folder/'request.json').write_text(json.dumps(req))
        subprocess.run([sys.executable,'-B','worker.py','test'],cwd=folder,check=True,timeout=35)
        status=json.loads((folder/'status.json').read_bytes())
        self.assertEqual('done',status['state'])
        structure.run('inspect',self.params,self.root)
        self.assertEqual(self.contacts(self.root),self.contacts(folder/'out'))
        report=studio_ssh.artifact(folder/'out','report.txt').read_bytes()
        self.assertEqual(link.sha(report),status['files']['report.txt'][2])
        link.verify_inspection(report,self.req['digest'],self.settings)


if __name__=='__main__':unittest.main()

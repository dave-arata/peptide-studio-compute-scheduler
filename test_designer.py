"""The queue, cache, and outputs live entirely in the test directory."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import studio_link as link
import studio_pdb
import studio_queue as q
import studio_structure
from test_topology import gly, pdb, atom_map

ROWS=gly(1)
PDB=pdb(ROWS)


class DesignerTests(unittest.TestCase):
    def setUp(self):
        temp=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',temp/'queue'))
        self.enterContext(patch.object(studio_pdb,'CACHE',temp/'cache'))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.enterContext(patch.object(q,'wake',side_effect=AssertionError('Unexpected dispatch')))
        self.enterContext(patch.object(link.design,'require_openmm',return_value=None))
        self.req=dict(title='Example',revision=2,identity='a'*64,digest=link.sha(PDB.encode()),
                      pdb=PDB,atoms=atom_map(ROWS),action='submit',kind='inspect',settings=dict(positions='7',radius=4))

    def send(self, **kw):
        return link.execute(q,dict(self.req,**kw))

    def open_task(self, job):
        with q.db() as c:
            row=link.one(c,job['id'])
        params=json.loads(row['params'])
        out=q.folder(row)
        out.mkdir(parents=True,exist_ok=True)
        return link.before(q,job['id'],params),params,out

    def finish(self,row,params,out):
        link.after(q,row,params,out)
        with q.db(True) as c:
            q.setstate(c,row['id'],'Complete','')

    def test_held_identity_and_history(self):
        self.assertEqual(self.send(action='history'),[])
        self.assertEqual(self.send(action='status')['state'],'Not submitted')
        first=self.send()
        self.assertEqual(first['state'],'Held')
        self.assertEqual(first['id'],self.send()['id'])
        self.assertEqual(first['id'],self.send(action='history')[0]['id'])
        self.assertEqual([],self.send(action='history',revision=3))
        self.assertEqual([],self.send(action='history',identity='b'*64))
        self.assertNotEqual(first['id'],self.send(settings=dict(positions='',radius=4))['id'])
        with self.assertRaisesRegex(ValueError,'frozen'):
            q.submit(dict(edit=first['id'],kind='inspect',params=json.loads(self.open_task(first)[0]['params'])))
        with patch.object(q,'wake'):
            q.change('cancel',first['id'])
        self.assertEqual('Cancelled',self.send(action='status')['state'])
        self.assertNotEqual(first['id'],self.send()['id'])

    def test_attached_result_rejected_when_modified(self):
        row,p,out=self.open_task(self.send())
        studio_structure.run('inspect',p,out)
        self.finish(row,p,out)
        self.assertIn(self.req['digest'],self.send(action='status')['report'])
        (out/'report.txt').write_text('different report')
        with self.assertRaisesRegex(ValueError,'saved result'):
            self.send(action='status')

    def test_invalid_input_and_mutated_manifest(self):
        for changes in (dict(identity='bad'),dict(revision=1.5),dict(pdb=PDB+' '),dict(kind='command')):
            with self.assertRaises(ValueError):
                self.send(**changes)
        job=self.send()
        row,p,_=self.open_task(job)
        with self.assertRaisesRegex(ValueError,'frozen'):
            link.before(q,job['id'],dict(p,radius=3))
        (link.storage(q,row)/'manifest.json').write_bytes(b'{}')
        with self.assertRaisesRegex(ValueError,'atom map'):
            link.before(q,job['id'],p)

    def test_engine_registration_and_selection(self):
        self.assertTrue({'design_numbering','design_relax'}<=set(q.protocols.menu(q.catalog())))
        task=self.send(kind='relax',settings={'ri':0})
        row,p,out=self.open_task(task)
        self.assertEqual((p['site'],row['kind'],row['device']),('7','design_relax','cpu'))
        (out/'design-result.json').write_bytes(link.encoded(dict(
            kind=row['kind'],site='2',digest=self.req['digest'],payload={})))
        with self.assertRaisesRegex(ValueError,'Wrong engine'):
            link.after(q,row,p,out)
        with self.assertRaisesRegex(ValueError,'observed chains'):
            self.send(kind='numbering',settings={},chains=[dict(id='A',sequence='A')])

    def test_dynamics_needs_verified_preparation(self):
        opts=dict(chain='A',ph=7.4)
        prep=self.send(kind='prepare',settings=opts)
        settings=dict(opts,platform='CPU',review='0'*64,production_ns=0.1,eq_ps=200,
                      replicas=1,temp=310,interval=20,seed=93000)
        def md(**changes):
            return self.send(kind='dynamics',settings=dict(settings,**changes))
        with self.assertRaisesRegex(ValueError,'preparation'):
            md()
        row,p,out=self.open_task(prep)
        model=out/'models/PDB'
        model.mkdir(parents=True)
        files={'system.xml':b'test system','protein.pdb':PDB.encode(),'start_nm.npy':b'coords'}
        digest=self.req['digest']
        files['model.json']=link.encoded(dict(reference_sha256=digest,system_sha256=link.sha(files['system.xml'])))
        for k,raw in files.items():
            (model/k).write_bytes(raw)
        (model/'input.pdb').write_bytes(PDB.encode())
        (model/'integrity.json').write_bytes(link.encoded({k:link.sha(v) for k,v in files.items()}))
        (out/'protocol.json').write_bytes(link.encoded(dict(pdb_sha256=digest,variants=['PDB'])))
        self.finish(row,p,out)
        with self.assertRaisesRegex(ValueError,'unsupported or changed'):
            md()
        token=self.send(kind='prepare',settings=opts,action='status')['topology']['token']
        job=md(review=token)
        self.assertEqual(job['state'],'Held')
        _,actual,_=self.open_task(job)
        self.assertTrue(actual['portable'])
        self.assertEqual(actual['previous'],str(out))
        self.assertEqual(actual['platform'],'CPU')
        with self.assertRaisesRegex(ValueError,'preparation'):
            md(review=token,ph=6)
        (model/'system.xml').write_bytes(b'modified')
        with self.assertRaisesRegex(ValueError,'checksums'):
            link.before(q,job['id'],actual)


if __name__=='__main__':
    unittest.main()

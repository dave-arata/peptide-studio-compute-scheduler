"""Offline submission, persistence and scope checks with one generated tripeptide."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import studio_designer
import studio_panel as panel
import studio_pdb
import studio_queue as q
import studio_site_refine as refine


PDB="""ATOM      1  N   ALA A   1      -1.458   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.551   1.422   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       1.452   1.749   0.773  1.00  0.00           O
ATOM      5  CB  ALA A   1       0.502  -0.793  -1.212  1.00  0.00           C
ATOM      6  N   ALA A   2       0.005   2.263  -0.872  1.00  0.00           N
ATOM      7  CA  ALA A   2       0.441   3.650  -0.974  1.00  0.00           C
ATOM      8  C   ALA A   2       0.310   4.370   0.364  1.00  0.00           C
ATOM      9  O   ALA A   2       1.231   5.059   0.802  1.00  0.00           O
ATOM     10  CB  ALA A   2      -0.372   4.353  -2.067  1.00  0.00           C
ATOM     11  N   ALA A   3      -0.840   4.205   1.008  1.00  0.00           N
ATOM     12  CA  ALA A   3      -1.094   4.838   2.297  1.00  0.00           C
ATOM     13  C   ALA A   3      -0.037   4.443   3.323  1.00  0.00           C
ATOM     14  O   ALA A   3       0.503   5.294   4.030  1.00  0.00           O
ATOM     15  CB  ALA A   3      -2.501   4.461   2.773  1.00  0.00           C
ATOM     16  OXT ALA A   3       0.236   3.225   3.394  1.00  0.00           O
TER
END
""".replace('\n','\r\n')


class SiteTests(unittest.TestCase):
    def setUp(self):
        self.tmp=Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(q,'HOME',self.tmp/'jobs'))
        self.enterContext(patch.object(studio_pdb,'CACHE',self.tmp/'cache'))
        self.enterContext(patch.dict(q.PY,main=Path(sys.executable)))
        self.wake=self.enterContext(patch.object(q,'wake'))
        self.r=dict(action='siteRefine',pdb=PDB,entryId='doc-1',revision=5,sites=[1],backbone=False)

    def submit(self,**changes):
        with patch.object(studio_designer,'require_openmm'):
            self.ticket=panel.request(q,'request',{**self.r,**changes})
        self.key=self.ticket['id']
        self.out=q.folder(self.ticket)
        self.out.mkdir(parents=True)
        with q.db() as c:
            self.row=c.execute(q.ROWS+'WHERE j.id=?',(self.key,)).fetchone()
        self.params=json.loads(self.row['params'])

    def result(self):
        return panel.request(q,'request',dict(action='siteResult',id=self.key))

    def complete(self):
        with q.db(True) as c:
            q.setstate(c,self.key,'Complete','Done')

    def test_queue_freezes_coordinates_and_scope(self):
        self.submit()
        self.wake.assert_called_once()
        self.assertEqual(self.row['target'],'local')
        self.assertEqual(self.row['device'],'cpu')
        self.assertEqual(self.row['kind'],refine.KIND)
        self.assertEqual(self.result(),dict(state='Queued',progress=0,message='',entryId='doc-1',
            revision=5,digest=refine.sha(PDB.encode()),sites=[1],backbone=False,id=self.key))
        path=Path(self.params['peptide'])
        self.assertEqual(path.read_bytes(),PDB.encode())
        path.write_bytes(PDB.replace('ALA','VAL').encode())
        with self.assertRaisesRegex(ValueError,'changed'):
            self.result()

    def test_index_and_complete_chain_validation(self):
        for args in [dict(sites=[]),dict(sites=[True]),dict(sites=[1,1]),dict(sites=[-1]),
                     dict(sites=[3]),dict(sites=[600]),dict(sites=list(range(33))),dict(sites='1'),
                     dict(sites=[1,3],backbone=True),dict(sites=[0],backbone=True),
                     dict(sites=[2],backbone=True),dict(sites=[1],backbone=1),
                     dict(backbone=True,sites=list(range(1,14))),dict(entryId='../model'),
                     dict(revision=True),dict(revision=-1)]:
            with self.subTest(args=args),self.assertRaises(ValueError):
                self.submit(**args)
        self.wake.assert_not_called()

    def test_reject_unsupported_records_and_breaks(self):
        for text in ['CONECT\n'+PDB,'MODEL        1\n'+PDB,'SSBOND\n'+PDB,'HETATM\n'+PDB,
                     PDB.replace('ALA A   3','ALA B   3'),PDB.replace('ALA','MSE'),
                     PDB.replace(' 0.005','12.005'),PDB.replace(' 0.005','   nan'),
                     PDB.replace(' OXT',' XXX'),PDB.replace('CB  ALA','CB AALA'),
                     PDB.replace('ATOM      2','ATOM      1'),PDB.replace('CB  ALA','H   ALA')]:
            with self.subTest(record=text[:34]),self.assertRaises(ValueError):
                self.submit(pdb=text)
        self.wake.assert_not_called()

    def test_side_and_loop_scope_are_distinct(self):
        raw=PDB.encode()
        self.assertEqual(refine.inspect(raw,[0,2],False)[1],[4,14])
        self.assertEqual(refine.inspect(raw,[1],True)[1],list(range(5,10)))
        self.assertEqual(refine.inspect(raw,[1],False)[1],[9])

    def test_output_receipt_and_tampering(self):
        self.submit()
        change=dict(i=9,serial=10,name='CB',x=-.377,y=4.36,z=-2.069)
        output=dict(coordinates=[change],before=12.0,after=10.0,openmm='mock')
        with patch.object(refine,'minimize',return_value=output):
            refine.run(refine.KIND,self.params,self.out)
        self.complete()
        self.assertEqual(self.result()['coordinates'],[change])
        for name in ['site-refinement.json','site-refined.pdb']:
            path=self.out/name
            original=path.read_bytes()
            path.write_bytes(original+b' ')
            with self.assertRaisesRegex(ValueError,'changed'):
                self.result()
            path.write_bytes(original)
        with q.db(True) as c:
            c.execute('UPDATE jobs SET params=? WHERE id=?',(json.dumps({**self.params,'revision':8}),self.key))
        with self.assertRaisesRegex(ValueError,'changed'):
            self.result()

    def test_verify_changed_scope_atom_identity_and_energy(self):
        rows,moving=refine.inspect(PDB.encode(),[1],False)
        atom=dict(i=9,serial=10,name='CB',x=-.377,y=4.36,z=-2.069)
        for change in [dict(i=8),dict(serial=9),dict(name='CA'),dict(x=float('nan'))]:
            with self.subTest(change=change),self.assertRaises(ValueError):
                refine.verify(dict(coordinates=[{**atom,**change}],before=10.,after=9.),rows,moving)
        with self.assertRaises(ValueError):
            refine.verify(dict(coordinates=[atom],before=10.,after=11.),rows,moving)

    def test_generic_form_freezes_source_and_accepts_valid_input(self):
        spec=q.catalog()[refine.KIND]
        path=self.tmp/'source.pdb'
        path.write_bytes(PDB.encode())
        with patch.object(studio_designer,'require_openmm'):
            params=q.validate(spec,dict(peptide=str(path),sites='0, 2',backbone=False))
        self.assertEqual(params['digest'],refine.sha(PDB.encode()))
        self.assertNotEqual(params['peptide'],str(path))
        self.assertEqual(refine.inputs(params)[1],[0,2])

    @unittest.skipUnless(__name__=='__main__' and '--openmm' in sys.argv,'Pass --openmm to run the local CPU minimizer.')
    def test_real_minimization_keeps_all_outside_atoms_fixed(self):
        for backbone in [False,True]:
            self.submit(backbone=backbone)
            refine.run(refine.KIND,self.params,self.out)
            self.complete()
            report=self.result()
            self.assertLessEqual(report['after'],report['before']+.001)
            raw=(self.out/'site-refined.pdb').read_bytes()
            moves=[a['i'] for a in report['coordinates']]
            self.assertEqual(moves,list(range(5,10)) if backbone else [9])
            fixed=[(a,b) for i,(a,b) in enumerate(zip(PDB.encode().splitlines(True),raw.splitlines(True))) if i not in moves]
            self.assertTrue(all(a==b for a,b in fixed))
            self.assertNotEqual(PDB.encode(),raw)


if __name__=='__main__':
    unittest.main(argv=[a for a in sys.argv if a!='--openmm'])

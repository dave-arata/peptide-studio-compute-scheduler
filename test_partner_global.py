"""Synthetic geometry checks for global, cyclic and masked partner review."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest

import studio_partner as kernel
import studio_partner_task as bridge
from test_partner import PDB, PARAMS, _fixture


def _trimer():
    # Chain C is deliberately renumbered and has different internal coordinates.
    # An exact C3 assembly must use copies of A, preserving the labels from C.
    third = []
    for i, line in enumerate(PDB.splitlines()[:12]):
        xyz = (float(line[30:38]) + .1*i, float(line[38:46])+30., 0.)
        third.append(f'ATOM  {27+i:5d}'+line[11:21]+'C'+f'{10+i//4:4d}    '+
                     ''.join(f'{x:8.3f}' for x in xyz)+line[54:])
    return PDB.split('END')[0]+'\n'.join(third+['TER','END',''])


def _record(text, p):
    return dict(kernel.run(text,p), version=1, digest='c'*64, settings=p)


def _wire(record):
    return bridge.verify(json.dumps(record,allow_nan=False),record)


class Validation(unittest.TestCase):
    def test_mask_and_chains(self):
        p = dict(PARAMS, mode='global', kind='antibody', mask='cdr', fixedSites=['A:2'])
        kernel.validate(p, PDB)
        for change in [dict(kind='protein'), dict(mask='auto'), dict(fixedSites=[]),
                       dict(mode='c3'), dict(mode='c2',fixed=['A','C']),
                       dict(restraints=[dict(fixed='A:3',mobile='B:1',distance=3)])]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                kernel.validate(dict(p,**change),PDB)

    def test_same_sequence_and_no_inter_copy_covalent_bond(self):
        p=dict(PARAMS,mode='c3',mobile=['B','C'])
        text=_trimer()
        kernel.validate(p,text)
        for invalid in [text.replace('GLY B   2','ALA B   2'),
                        text+'CONECT   14   27\n',
                        text+'SSBOND   3 CYS B    1    CYS C   10\n']:
            with self.assertRaises(ValueError):
                kernel.validate(p,invalid)

    def test_old_scheduled_task_identity_is_unchanged(self):
        fields = {r['key']:r for r in bridge.specs()[0]['fields']}
        self.assertTrue({'global','c2','c3'}<=set(fields['mode']['options']))
        self.assertEqual(fields['mask']['options'],['none','cdr'])
        p=dict(PARAMS, fixed='A',mobile='B',fixedSites='A:2',mobileSites='',restraints='')
        self.assertEqual(bridge.settings(p),bridge.settings(dict(p,mask='none')))
        self.assertNotIn('mask',bridge.settings(p))
        self.assertEqual(bridge.settings(dict(p,mask='cdr'))['mask'],'cdr')


class GlobalReview(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import numpy
            import scipy
        except ImportError as exc:
            raise unittest.SkipTest('Requires NumPy and SciPy.') from exc
        cls.np=numpy
        cls.p=dict(PARAMS,mode='global',samples=64)
        cls.result=_record(PDB,cls.p)
        cls.ring=_record(_trimer(),dict(PARAMS,mode='c3',mobile=['C','B'],
                         restraints=[dict(fixed='A:2',mobile='C:11',distance=4)]))

    def test_global_seed_and_translation_independence(self):
        far=kernel.run(_fixture(100.),self.p)
        self.assertEqual(far['referenceContacts'],0)
        self.assertTrue(all(p['fnat'] is None for p in far['poses']))
        np=self.np
        for pose,other in zip(self.result['poses'],far['poses']):
            self.assertAlmostEqual(pose['score'],other['score'],places=5)
            np.testing.assert_allclose(pose['rotation'],other['rotation'],atol=1.e-4)
            np.testing.assert_allclose(pose['translation'],
                np.array(other['rotation'])@[0,95,0]+other['translation'],atol=1.e-4)
        self.assertIsNone(kernel.run(PDB,self.p,paused=lambda:True))

    def test_replay_and_count_once_per_endpoint(self):
        np=self.np
        result=_wire(self.result)
        _,moving,_=kernel._prepare(self.p,PDB)
        ca=np.array(moving.coordinates)[moving.ca]
        def coords(p):
            return ca @ np.array(p['rotation']).T+p['translation']
        seen=list(result['clustering']['unassigned'])
        for pose in result['poses']:
            self.assertEqual(pose['population'],len(pose['members']))
            self.assertEqual(pose['representative'],pose['members'][0])
            seen.extend(pose['members'])
            for member in pose['members']:
                trial=result['trials'][member-1]
                self.assertEqual(trial['rank'],pose['rank'])
                deviation=np.sqrt(np.mean(((coords(trial)-coords(pose))**2).sum(axis=1)))
                self.assertLess(deviation,2.)
                self.assertAlmostEqual(deviation,trial['rmsdToRepresentative'])
        self.assertEqual(sorted(seen),list(range(1,self.p['samples']+1)))
        self.assertTrue(any(p['population']>1 for p in result['poses']))

    def test_closed_cyclic_images_and_chain_order(self):
        np=self.np
        for n,record in [(2,_record(PDB,dict(PARAMS,mode='c2'))),(3,self.ring)]:
            record=_wire(record)
            self.assertNotIn('transforms',record['start'])
            for pose in record['poses']:
                self.assertEqual([tr['chain'] for tr in pose['transforms']],record['settings']['mobile'])
                point=np.array([3.1,2.5,-4.9])
                expected=point.copy()
                for tr in pose['transforms']:
                    expected=np.array(pose['rotation'])@expected+pose['translation']
                    actual=np.array(tr['rotation'])@point+tr['translation']
                    np.testing.assert_allclose(expected,actual,atol=1.e-9)
                expected=np.array(pose['rotation'])@expected+pose['translation']
                np.testing.assert_allclose(expected,point,atol=1.e-9)
                if n==3:
                    xyz=np.array(kernel._prepare(record['settings'],_trimer())[0].coordinates)
                    transformed=xyz@np.array(pose['rotation']).T+pose['translation']
                    nearest=np.linalg.norm(xyz[4:8,None,:]-transformed[None,4:8,:],axis=2).min()
                    self.assertAlmostEqual(pose['restraints'][0]['distance'],nearest)
                    self.assertEqual(pose['violations'],int(nearest>4))

    def test_mask_keeps_contact_penalties(self):
        p=dict(PARAMS,mode='global',kind='antibody',fixedSites=['A:2'])
        overlap=_fixture(0.)
        masked=kernel.run(overlap,dict(p,mask='cdr'))['start']
        plain=kernel.run(overlap,p)['start']
        self.assertEqual(masked['clashes'],plain['clashes'])
        self.assertGreater(masked['clashes'],0)
        self.assertLess(masked['score'],plain['score'])
        self.assertEqual(masked['maskContacts'],sum(pair['fixed']!='A:2' for pair in masked['pairs']))

    def test_corrupt_symmetry_and_lineage_are_rejected(self):
        for change in [lambda r:r['poses'][0]['members'].append(1),
                       lambda r:r['poses'][0].update(population=0),
                       lambda r:r['poses'][0].update(violations=14),
                       lambda r:r['poses'][0]['transforms'][1].update(translation=[1,2,3]),
                       lambda r:r['poses'][0]['transforms'][1].update(rotation=[[1,0,0],[0,1,0],[0,0,1]]),
                       lambda r:r['trials'][0].update(id=22),
                       lambda r:r['trials'][0].update(score=float('nan')),
                       lambda r:r['clustering'].update(assigned=-1),
                       lambda r:r.pop('trials')]:
            record=deepcopy(self.ring)
            change(record)
            with self.assertRaises(ValueError):
                bridge.verify(json.dumps(record),record)

    def test_worker_roundtrip_and_pause(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            path=root/'input.pdb'
            path.write_text(_trimer(),encoding='ascii')
            p=dict(PARAMS,mode='c3',fixed='A',mobile='C,B',peptide=str(path),
                   fixedSites='',mobileSites='',restraints='A:1 C:10 4',mask='none')
            bridge.validate(bridge.TASK,p)
            (root/'pause.request').touch()
            with redirect_stdout(StringIO()):
                bridge.run(bridge.TASK,p,root)
                self.assertTrue((root/'paused').is_file())
                (root/'pause.request').unlink()
                bridge.run(bridge.TASK,p,root)
            result=json.loads((root/'design-result.json').read_text(encoding='utf8'))
            self.assertEqual(_wire(result)['settings'],bridge.settings(p))


if __name__=='__main__':
    unittest.main()

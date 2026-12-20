"""Offline playback tests. All coordinates are synthetic and local to these tests."""
import base64
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

try:
    import numpy as np
except ImportError:
    np=None

import studio_playback as play


def protocol(eq=4,prod=8,eq_stride=1,stride=2):
    return dict(eq_ps=eq,production_ps=prod,
                parameters=dict(interval=4,eq_stride=eq_stride,stride=stride))


class ClockTest(unittest.TestCase):
    def test_times(self):
        t=play._timeline(protocol())
        self.assertEqual([play._time(t,i) for i in range(t['frames'])],[0,1,2,3,4,6,8,10,12])
        self.assertEqual(play._timeline(protocol(eq=0,eq_stride=3))['frames'],5)
        for invalid in [protocol(eq=3),protocol(stride=3),protocol(prod=0),protocol(eq_stride=-1)]:
            with self.assertRaises(ValueError):
                play._timeline(invalid)

    def test_job_id_is_not_a_path(self):
        for bad in ['../links','a'*33,0,None]:
            with self.assertRaises(ValueError):
                play._read_record(None,bad)


@unittest.skipUnless(np is not None,'numpy required for playback')
class FramesTest(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out=Path(temp.name)
        self.folder=self.out/'models'/'PDB'
        self.folder.mkdir(parents=True)
        self.run=self.out/'runs'/'PDB_2'
        self.run.mkdir(parents=True)
        self.coords=np.arange(6*3,dtype=float).reshape((6,3))/20
        initial=self.folder/'start_nm.npy'
        np.save(initial,self.coords)
        self.hashes={'system.xml':'test','start_nm.npy':play.sha(initial.read_bytes())}
        self.ids=[0,2,3]
        for end,stride in [(4,1),(8,2),(12,2)]:
            times=np.arange(end-4+stride,end+1,stride)
            xyz=np.stack([self.coords[:4]+i for i in times])
            np.savez(self.run/f'part_{end:07d}.npz',system='test',time_ps=times,xyz_nm=xyz)
        self.meta=dict(play._timeline(protocol()),chunk=3,replicas=[2],token='1'*64)
        self.info=dict(nprotein=4,atoms=6)

    def page(self,start):
        return np.stack(list(play._positions(self.meta,self.folder,self.out,self.hashes,
                                             self.info,self.ids,2,start)))

    def test_nm_to_angstrom_and_mapping_across_files(self):
        for start,times in [(0,[0,1,2]),(4,[4,6,8]),(7,[10,12])]:
            np.testing.assert_allclose(self.page(start),[(self.coords[self.ids]+i)*10 for i in times])

    def test_reject_changed_system_times_count_coordinates_and_start(self):
        p=self.run/'part_0000008.npz'
        for bad in [dict(system='other'),dict(time_ps=[5,8]),
                    dict(xyz_nm=np.ones((2,3,3))),dict(xyz_nm=np.full((2,4,3),float('nan')))]:
            valid=dict(system='test',time_ps=[6,8],xyz_nm=np.ones((2,4,3)))
            np.savez(p,**{**valid,**bad})
            with self.assertRaises(ValueError):
                self.page(5)
        p.unlink()
        with self.assertRaises(ValueError):
            self.page(5)
        self.hashes['start_nm.npy']='changed'
        with self.assertRaises(ValueError):
            self.page(0)

    def test_unequal_atom_sets_and_page_checks(self):
        source=self.coords[self.ids]*10
        info=(self.meta,[],source,[],self.ids,self.out,self.hashes,self.info)
        req=dict(id='2'*32,token=self.meta['token'],start=7,replica=2,align=False)
        with patch.object(play,'_read_record',return_value=info):
            result=play.request(None,req)
            np.testing.assert_allclose(result['rmsd'],np.sqrt(3)*np.array([100,120]))
            raw=np.frombuffer(base64.b64decode(result['xyz']),dtype='<f4').reshape((2,3,3))
            np.testing.assert_allclose(raw,self.page(7))
            for bad in [dict(token='stale'),dict(start=-1),dict(replica=1),dict(align=1)]:
                with self.assertRaises(ValueError):
                    play.request(None,{**req,**bad})

    def test_rigid_superposition_preserves_chirality(self):
        target=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,0,1]])
        rotated=target@np.array([[0.,-1,0],[1,0,0],[0,0,1]])+[1,2,3]
        all_atoms=np.arange(4)
        np.testing.assert_allclose(play._fit(rotated,target,all_atoms),target,atol=1e-12)
        mirror=target*np.array([-1.,1,1])
        self.assertGreater(np.linalg.norm(play._fit(mirror,target,all_atoms)-target),.1)
        with self.assertRaises(ValueError):
            play._fit(self.coords,self.coords,all_atoms)


if __name__=='__main__':
    unittest.main()

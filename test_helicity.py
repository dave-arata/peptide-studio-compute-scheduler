"""Offline torsion and sampling tests using a public structure and temporary blocks."""
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import studio_helicity as helix
import studio_playback as playback

PARENT = 'a'*32
P = dict(parent=PARENT, startPs=0, endPs=0, runs='all', every=1)
META = dict(replicas=[1, 2], stride=2, production=20, eq=4, step=4, token='e'*64, digest='f'*64)
SOURCE = Path(__file__).resolve().parent / 'molecule-examples' / '1UBQ.pdb'
LINES = [line for line in SOURCE.read_text(encoding='ascii').splitlines()
         if line.startswith('ATOM  ') and 22 <= int(line[22:26]) <= 33]
XYZ = np.array([[float(line[k:k+8]) for k in (30, 38, 46)] for line in LINES])
REFLECTED = XYZ * np.array([-1., 1., 1.])


class Geometry(unittest.TestCase):
    def test_angle_sign_and_degeneracy(self):
        a, b, c = np.array([0., 1., 0.]), np.zeros(3), np.array([1., 0., 0.])
        for angle in [-120, -57, -47, 0, 56, 120]:
            x = math.radians(angle)
            self.assertAlmostEqual(float(helix._angles(a, b, c, [1, math.cos(x), math.sin(x)])), angle)
        self.assertTrue(np.isnan(helix._angles(a, b, b, c)))
        self.assertTrue(np.isnan(helix._angles(c, b, c, a)))

    def test_angle_boundaries_and_consecutive_triples(self):
        phi = np.array([[-90, -60, -30, -29, -58, -55, -60, -60, -60, -60]])
        psi = np.array([[-77, -48, -17, -20, -33, -65, np.nan, -55, -55, -78]])
        states = helix._classify(phi, psi, np.ones_like(phi, dtype=bool))
        self.assertEqual(states.tolist(), [[1, 1, 1, 0, 0, 0, -1, 0, 0, 0]])

    def test_trace_direction_and_chain_breaks(self):
        sites, row = helix.layout(LINES)
        self.assertEqual(len(sites), 12)
        mapped = np.array([XYZ, REFLECTED, XYZ + [10, -7, 1]])[:, row]
        same = np.ones(len(sites)-1, dtype=bool)
        a, b, c = helix._frames(mapped, same)
        np.testing.assert_array_equal(a, [-1] + [1]*10 + [-1])
        np.testing.assert_array_equal(b, [-1] + [0]*10 + [-1])
        np.testing.assert_array_equal(a, c)
        same[5] = False
        expected = [-1]+[1]*4+[-1, -1]+[1]*4+[-1]
        np.testing.assert_array_equal(helix._frames(mapped[:1], same)[0], expected)
        mapped[:, 6:] += 10.
        np.testing.assert_array_equal(helix._frames(mapped[:1], np.ones_like(same))[0], expected)

    def test_layout_does_not_guess_ambiguous_residues(self):
        ca = next(i for i, line in enumerate(LINES) if line[12:16].strip() == 'CA')
        edited = [line[:26]+'A'+line[27:] if line[22:26].strip() == '22' else line for line in LINES]
        sites, rows = helix.layout(edited[:ca] + [edited[ca]] + edited[ca:])
        self.assertEqual(sites[0]['position'], '22A')
        self.assertEqual(rows[0][1], -1)
        edited[ca] = edited[ca][:16]+'B'+edited[ca][17:]
        self.assertEqual(helix.layout(edited)[1][0][1], -1)
        with self.assertRaises(ValueError):
            helix.layout(LINES + LINES)


class Samples(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        ids = np.arange(len(XYZ))[::-1].tolist()
        self.record = (META, LINES, None, None, ids, self.folder, {'system.xml':'test'}, dict(nprotein=len(XYZ)))
        self.enterContext(patch.object(playback, '_read_record', return_value=self.record))
        self.block(1, 8, XYZ, REFLECTED)
        self.block(1, 20, XYZ, XYZ)
        self.block(2, 8, REFLECTED, REFLECTED)

    def block(self, replica, end, a, b, system='test'):
        dest = self.folder/'runs'/f'PDB_{replica}'/f'part_{end:07d}.npz'
        dest.parent.mkdir(parents=True, exist_ok=True)
        np.savez(dest, time_ps=[end-2, end], system=system, xyz_nm=np.array([a, b])[:, ::-1] / 10)

    def calc(self, **changes):
        return helix.calculate(None, dict(P, **changes), progress=lambda _: None)

    def test_missing_intervals_and_replica_weighting(self):
        report = self.calc()
        json.dumps(report, allow_nan=False)
        first, second = report['runs']
        self.assertEqual((report['startPs'], report['endPs']), (0, 20))
        self.assertEqual(first['times'], [2, 4, 14, 16])
        self.assertEqual(first['missing'], [dict(startPs=6, endPs=12), dict(startPs=18, endPs=20)])
        self.assertEqual(first['states'][0], '-1111111111-')
        self.assertEqual(first['states'][1], '-0000000000-')
        self.assertEqual(first['fraction'], 0.75)
        self.assertEqual(second['fraction'], 0)
        self.assertEqual(report['mean'], .375)
        self.assertAlmostEqual(report['sd'], .75/math.sqrt(2))
        self.assertEqual(report['perSite'][0], dict(n=0, mean=None, sd=None))
        self.assertEqual(report['perSite'][5], dict(n=2, mean=report['mean'], sd=report['sd']))

    def test_inclusive_time_and_no_imputation(self):
        report = self.calc(startPs=3, endPs=16, every=3, runs='2,1')
        self.assertEqual(report['runs'][1]['times'], [4, 16])
        self.assertEqual(report['runs'][1]['missing'], [dict(startPs=10, endPs=10)])
        empty = self.calc(startPs=6, endPs=10)
        self.assertIsNone(empty['mean'])
        self.assertIsNone(empty['sd'])
        self.assertEqual(empty['runs'][0]['times'], [])
        self.assertTrue(all(s['n'] == 0 for s in empty['perSite']))
        single = self.calc(startPs=14, endPs=14)
        self.assertEqual(single['mean'], 1)
        self.assertIsNone(single['sd'])
        self.assertIsNone(single['runs'][1]['fraction'])

    def test_degenerate_and_corrupt_frames(self):
        self.block(1, 8, XYZ, np.zeros_like(XYZ))
        r = self.calc(runs='1', endPs=4)['runs'][0]
        self.assertEqual(r['states'][1], '-'*12)
        self.assertEqual(r['fraction'], 1.)
        self.block(1, 8, XYZ, XYZ, 'wrong-system')
        with self.assertRaisesRegex(ValueError, 'Incorrect simulation'):
            self.calc()

    def test_schedule_validation(self):
        for change in [dict(runs='1,1'), dict(runs='3'), dict(runs='0'), dict(every=0),
                       dict(endPs=1), dict(startPs=8, endPs=6), dict(every=True)]:
            with self.assertRaises(ValueError):
                self.calc(**change)
        for count in (4, 5001):
            with self.assertRaises(ValueError):
                helix.plan(META, [None]*count, P)
        with self.assertRaises(ValueError):
            helix.plan(dict(META, production=10000), [None]*2000, P)

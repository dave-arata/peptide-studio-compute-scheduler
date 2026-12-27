"""Independent synthetic coordinates and loop ensemble regression tests."""
import itertools
import math
import unittest

import numpy as np
import studio_loop_model as loops

# Synthetic helix from Designer's buildPeptide('AAAAAAAA'), in angstroms.
HELIX = [
    [[-1.458,0,0],[0,0,0],[0.551,1.422,0],[1.452,1.749,0.773],[0.502,-0.793,-1.212]],
    [[0.005,2.263,-0.872],[0.441,3.65,-0.974],[0.31,4.37,0.364],[1.231,5.059,0.802],[-0.372,4.353,-2.067]],
    [[-0.84,4.205,1.008],[-1.094,4.838,2.297],[-0.037,4.443,3.323],[0.503,5.294,4.03],[-2.501,4.461,2.773]],
    [[0.253,3.149,3.398],[1.246,2.639,4.337],[2.599,3.309,4.126],[3.243,3.745,5.081],[1.347,1.118,4.184]],
    [[3.026,3.388,2.87],[4.303,4.005,2.531],[4.372,5.442,3.035],[5.362,5.851,3.64],[4.508,3.935,1.014]],
    [[3.313,6.204,2.781],[3.251,7.597,3.208],[3.441,7.721,4.716],[4.216,8.553,5.187],[1.914,8.2,2.763]],
    [[2.729,6.887,5.467],[2.818,6.902,6.922],[4.254,6.685,7.389],[4.751,7.406,8.254],[1.879,5.834,7.493]],
    [[4.914,5.687,6.812],[6.293,5.373,7.167],[7.202,6.581,6.968],[8.006,6.915,7.839],[6.766,4.176,6.335]],
]
NAMES = ['N', 'CA', 'C', 'O', 'CB']


def chain(rows=HELIX, marker_atoms=False):
    lines = []
    for i, row in enumerate(rows):
        res, atoms = 'ALA', dict(zip(NAMES, row))
        # Synthetic markers on the fixed anchors exercise H3 detection.
        if marker_atoms and i == 0:
            res = 'CYS'
            atoms['SG'] = np.asarray(atoms['CB']) + [0., 0., -1.8]
        if marker_atoms and i == len(rows)-1:
            res = 'TRP'
            atoms['NE1'] = np.asarray(atoms['CB']) + [2., 0., -2.]
            atoms['CH2'] = np.asarray(atoms['CB']) + [4., -2., -2.]
        for name, (x, y, z) in atoms.items():
            lines.append(f'ATOM  {len(lines)+1:5d} {(" "+name):4s} {res} A{i+1:4d}    '
                         f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2s}')
    sites = [dict(ri=i, atoms=[dict(name=k, element=k[0], x=x, y=y, z=z)
                               for k, (x, y, z) in zip(NAMES, HELIX[0])])
             for i in range(1, len(rows)-1)]
    opts = dict(seed=13, attempts=32, keep=3, sites=sites)
    return ('\n'.join(lines)+'\nEND\n').encode(), opts


class LoopModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw, cls.options = chain()
        cls.events = []
        cls.models = loops.predict(cls.raw, cls.options, lambda n,s: cls.events.append((n,s)))

    def test_predictions_are_independent_of_hidden_coordinates(self):
        # Deliberately scramble each held-out residue with different offsets.
        lines = self.raw.decode().splitlines()
        for i, line in enumerate(lines):
            if line.startswith('ATOM') and 2 <= int(line[22:26]) <= 7:
                lines[i] = line[:30] + f'{100+i:8.3f}{-i:8.3f}{i/3:8.3f}' + line[54:]
        withheld = '\n'.join(lines).encode()
        self.assertNotEqual(withheld, self.raw.rstrip())
        self.assertEqual(self.models, loops.predict(withheld, self.options))
        self.assertEqual(self.models, loops.predict(self.raw, self.options))

    def test_bonds_anchors_distinctness_and_sort_order(self):
        self.assertEqual(len(self.models), 3)
        self.assertGreater(len(self.events), 2)
        self.assertEqual(self.events, sorted(self.events, key=lambda event:event[0]))
        self.assertEqual(self.models, sorted(self.models, key=lambda m:m['score']))
        traces = []
        for candidate in self.models:
            self.assertTrue(math.isfinite(candidate['score']))
            self.assertLessEqual(candidate['closure'], .04)
            self.assertEqual([s['ri'] for s in candidate['sites']], list(range(1, 7)))
            residues = [s['positions'] for s in candidate['sites']]
            prior_c = HELIX[0][2]
            for r in residues:
                self.assertEqual(set(r), set(NAMES))
                for a, b, bond in [('N', 'CA', 1.458), ('CA', 'C', 1.525),
                                   ('C', 'O', 1.231), ('CA', 'CB', 1.533)]:
                    self.assertAlmostEqual(math.dist(r[a], r[b]), bond, delta=.01)
                self.assertAlmostEqual(math.dist(prior_c, r['N']), 1.329, delta=.001)
                prior_c = r['C']
            self.assertAlmostEqual(math.dist(prior_c, HELIX[-1][0]), 1.329, delta=.057)
            traces.append(np.array([r['CA'] for r in residues]))
        for a, b in itertools.combinations(traces, 2):
            self.assertGreaterEqual(np.sqrt(np.sum((a-b)**2)/len(a)), .5)

    def test_v2_long_loop_masking_repeatability_and_distinctness(self):
        # Bring the right flanking CA within 9 A of the left. Only the
        # flanking rows carry meaningful coordinates in this synthetic case.
        right = np.array(HELIX[-1]) - HELIX[-1][1] + [6., 0., 0.]
        mobile = [np.array(HELIX[1+i%5]) + [0., 0., i*4.] for i in range(10)]
        raw, opts = chain([HELIX[0], *mobile, right])
        other, _ = chain([HELIX[0], *(row + [50., 3., -5.] for row in mobile), right])
        self.assertNotEqual(raw, other)
        opts.update(method='anchored-loop-v2')
        events = []
        models = loops.predict(raw, opts, lambda n, s: events.append(n))
        self.assertEqual(models, loops.predict(other, opts))
        self.assertEqual(events, sorted(events))
        self.assertEqual(len(models), opts['keep'])
        self.assertEqual(models, sorted(models, key=lambda m:m['score']))
        traces = []
        for m in models:
            self.assertLessEqual(m['closure'], .04)
            self.assertGreaterEqual(m['score'], 0.)
            self.assertTrue(math.isfinite(m['score']))
            traces.append(np.array([r['positions']['CA'] for r in m['sites']]))
        for a, b in itertools.combinations(traces, 2):
            self.assertGreaterEqual(np.sqrt(np.sum((a-b)**2)/len(a)), .5)

    def test_v3_held_out_hairpin_repeatability_closure_and_diversity(self):
        right = np.array(HELIX[-1]) - HELIX[-1][1] + [6., 0., 0.]
        mobile = [np.array(HELIX[1+i%5]) + [0., 0., i*4.] for i in range(16)]
        raw, opts = chain([HELIX[0], *mobile, right], marker_atoms=True)
        other, _ = chain([HELIX[0], *(row + [50., 3., -5.] for row in mobile), right],
                         marker_atoms=True)
        opts.update(method='anchored-loop-v3', attempts=16)
        events = []
        models = loops.predict(raw, opts, lambda n, label: events.append((n, label)))
        self.assertNotEqual(raw, other)
        self.assertEqual(models, loops.predict(other, opts))
        self.assertIn('hairpin', events[0][1])
        self.assertEqual(events, sorted(events, key=lambda event: event[0]))
        self.assertEqual(len(models), opts['keep'])
        self.assertEqual(models, sorted(models, key=lambda m: m['score']))
        traces = []
        for model in models:
            self.assertTrue(math.isfinite(model['score']))
            self.assertLessEqual(model['closure'], .04)
            traces.append(np.array([r['positions']['CA'] for r in model['sites']]))
        for a, b in itertools.combinations(traces, 2):
            self.assertGreaterEqual(np.sqrt(np.sum((a-b)**2)/len(a)), 1.2)

    def test_v3_falls_back_exactly_outside_anchor_and_length_range(self):
        for count, distance, markers in [(11, 6., True), (12, 6., False), (13, 8., True)]:
            with self.subTest(length=count, distance=distance, markers=markers):
                right = np.array(HELIX[-1]) - HELIX[-1][1] + [distance, 0., 0.]
                mobile = [np.array(HELIX[1]) + [0., 0., i*4.] for i in range(count)]
                raw, opts = chain([HELIX[0], *mobile, right], marker_atoms=markers)
                opts.update(attempts=16)
                self.assertEqual(loops.predict(raw, dict(opts, method=loops.MULTI_METHOD)),
                                 loops.predict(raw, dict(opts, method=loops.LONG_METHOD)))

    def test_v3_guidance_is_frame_independent_and_preserves_proline(self):
        left = np.array(HELIX[0])
        right = np.array(HELIX[-1]) - HELIX[-1][1] + [6., 0., 0.]
        def steer(n, a, b):
            a, b = dict(zip(NAMES, a)), dict(zip(NAMES, b))
            build = loops._kinematics(a, b, n)
            rng = np.random.default_rng(123)
            seq = ['ALA', 'PRO'] + ['ALA']*(n-2)
            q = loops._guided_seeds(rng, 4, seq, True)
            carbon = loops._anchor_carbon(b, np.full(len(q), -115*loops.RAD))
            loops._long_starts(rng, q, seq, build, a, b, carbon)
            self.assertTrue(np.isfinite(q).all())
            self.assertLessEqual(np.max(np.abs(q[:, ::3])), 8*loops.RAD)
            np.testing.assert_array_equal(q[:, 4], -65*loops.RAD)
            frames = loops._backbones(build(q), q, seq)
            return q, [loops._long_penalty(frame, a, b) for frame in frames]
        for n in (12, 18):
            with self.subTest(length=n):
                original, penalties = steer(n, left, right)
                # Proper rotation by 120 degrees around (1, 1, 1), plus translation.
                rotated, moved = steer(n, left[:, [2, 0, 1]]+4., right[:, [2, 0, 1]]+4.)
                np.testing.assert_allclose(rotated, original, atol=1.e-8)
                np.testing.assert_allclose(moved, penalties, atol=1.e-8)

    def test_legacy_method_is_preserved(self):
        self.assertEqual(self.models, loops.predict(self.raw, dict(self.options, method='anchored-loop-v1')))

    def test_kink_dihedral_sign_and_soft_penalty(self):
        # Synthetic CA trace with the central bond along +X. Reflect just
        # the terminal CA about the XY plane to reverse the dihedral.
        tau, alpha = np.deg2rad([101., 39.])
        main = np.zeros((3, 4, 3))
        main[0, 1] = [np.cos(tau), np.sin(tau), 0.]
        main[2, 1] = [1., 0., 0.]
        right = dict(CA=np.array([1., np.cos(alpha), np.sin(alpha)]),
                     N=np.array([2., 0., 0.]), C=np.array([1., 2., 1.]),
                     NE1=np.array([0., 0., 2.95]))
        for sign in [1, -1]:
            right['CA'][2] = sign*np.sin(alpha)
            main[2, 2] = loops._anchor_carbon(right, -115*loops.RAD)
            self.assertAlmostEqual(np.linalg.norm(main[2, 2]-right['N']), 1.329)
            self.assertAlmostEqual(loops._stem_penalty(main, right, False), 0.)
            actual = loops._stem_penalty(main, right, True)
            self.assertAlmostEqual(actual, ((1-sign)*alpha/.43)**2)

    def test_invalid_settings_and_anchor_rejected(self):
        for values in [dict(attempts=5), dict(seed=-1), dict(keep=30), dict(sites=[]),
                       dict(sites=self.options['sites'][::2])]:
            with self.assertRaises(ValueError):
                loops.predict(self.raw, {**self.options, **values})
        bad = self.raw.replace(b'   6.293', b' 106.293')
        with self.assertRaisesRegex(ValueError, 'anchor'):
            loops.predict(bad, self.options)

    def test_joint_rotamer_search_matches_exhaustive_selection(self):
        # Place an obstacle at one orientation of a terminal oxygen. Independent
        # exhaustive assignment enumerates all 3**3 paths through these sites.
        template = {name:np.array(xyz) for name, xyz in zip(NAMES, HELIX[0])}
        template['OG'] = np.array([1.859, -.412, -1.443])
        rotamers = loops._local_template('SER', template)
        main = np.array(HELIX[1:4])[:, :4]
        choices = [loops._map(rotamers, frame)[1] for frame in main]
        obstacle = choices[0][0, -1]
        static = np.array([obstacle]), np.array(['C']), np.array([-3])
        score, clashes, _, indices = loops._pack(main, [rotamers]*3, static)
        names = rotamers[0]
        near = loops._near_bond(names, names)
        def penalties(picks):
            conf = [options[p] for options, p in zip(choices, picks)]
            distances = [math.dist(a, obstacle) for residue in conf for a in residue]
            for i, j in itertools.combinations(range(3), 2):
                distances.extend(math.dist(a, b) for x, a in enumerate(conf[i])
                                 for y, b in enumerate(conf[j]) if j > i+1 or not near[x, y])
            count = sum(d < 2. for d in distances)
            return sum(18*max(0., 2.85-d)**2 for d in distances) + 80*count, count
        expected, count = min(penalties(k) for k in itertools.product(range(3), repeat=3))
        self.assertAlmostEqual(score, expected)
        self.assertEqual(clashes, count)
        self.assertNotEqual(indices[0], 0)


if __name__ == '__main__':
    unittest.main()

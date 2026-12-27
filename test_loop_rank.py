"""Numerical and masking tests for the cross-seed loop review."""
import copy
import math
import unittest

import numpy as np

from studio_loop_rank import _contacts, _environment, rank
from test_loop_model import chain


class LoopRankTests(unittest.TestCase):
    def setUp(self):
        self.raw, self.opts = chain()
        self.ids = [s['ri'] for s in self.opts['sites']]

    def model(self, x, cost=0., clashes=0):
        sites = [dict(ri=i, positions=dict(CA=[x, i, 0.])) for i in self.ids]
        return dict(sites=sites, score=cost, clashes=clashes)

    def test_one_nearest_trace_per_other_successful_seed(self):
        # Seed 2 has two models, seed 3 has one. Seed 4 failed to close.
        runs = [dict(seed=1, models=[self.model(0), self.model(.1)]),
                dict(seed=2, models=[self.model(8), self.model(2)]),
                dict(seed=3, models=[self.model(4)]),
                dict(seed=4, models=[], error='No closure.')]
        before = copy.deepcopy(runs)
        order = rank(self.raw, self.opts, runs)
        self.assertEqual(runs, before)
        self.assertEqual(order, rank(self.raw, self.opts, list(reversed(runs))))
        self.assertEqual(len(order), 5)
        self.assertEqual({(r['seed'], r['rank']) for r in order},
                         {(1, 1), (1, 2), (2, 1), (2, 2), (3, 1)})
        self.assertEqual(order, sorted(order, key=lambda r: (r['score'], r['seed'], r['rank'])))
        row = next(r for r in order if r['seed'] == 1 and r['rank'] == 1)
        self.assertEqual(row['support'], 1)
        self.assertAlmostEqual(row['distance'], math.sqrt((2**2 + 4**2) / 2))
        self.assertAlmostEqual(row['score'], 2 * row['distance'])
        self.assertEqual((order[0]['seed'], order[0]['rank']), (2, 2))

    def test_trace_rms_uses_all_residues_and_fixed_frame(self):
        m = self.model(0)
        m['sites'][1]['positions']['CA'][0] += 6.
        rows = rank(self.raw, self.opts, [dict(seed=2, models=[m]), dict(seed=1, models=[self.model(0)])])
        self.assertAlmostEqual(rows[0]['distance'], 6 / math.sqrt(len(self.ids)))
        self.assertEqual(rows[0]['support'], 0)
        self.assertEqual(rows[1]['distance'], rows[0]['distance'])

    def test_clash_cost_geometry_and_wrapped_seed_ties(self):
        runs = [dict(seed=2147483647, models=[self.model(0), self.model(0, clashes=1)]),
                dict(seed=0, models=[self.model(0), self.model(0), self.model(0, cost=6)])]
        order = rank(self.raw, self.opts, runs)
        self.assertEqual([(r['seed'], r['rank']) for r in order],
                         [(0, 1), (0, 2), (2147483647, 1), (0, 3), (2147483647, 2)])
        self.assertEqual([r['score'] for r in order], [0., 0., 0., 1., 100.])

    def test_contact_is_a_unique_residue_pair_and_uses_nearest_atom(self):
        fixed = np.array([[x, 0., 0.] for x in [3., 3.5, 2.99, 3.8, 4.5, 4.49]])
        owners = np.array([0, 0, 1, 1, 2, 3])
        sites = [dict(positions=dict(CA=[0., 0., 0.], N=[-.1, 0., 0.]))]
        # Owner 0 counts once. Owner 1 is too close, 2 is too far.
        self.assertEqual(_contacts(sites, fixed, owners), 2)
        self.assertEqual(_contacts(sites * 2, fixed, owners), 4)

    def test_hidden_coordinates_anchors_and_heterogens_do_not_count(self):
        # Reduce the synthetic loop to residues 3-6. Only residues 1 and 8
        # are now outside both the loop and its two flanking anchors.
        self.opts['sites'] = self.opts['sites'][1:-1]
        self.ids = self.ids[1:-1]
        lines = self.raw.decode().splitlines()
        lines.insert(-1, 'HETATM  201  C1  LIG B  21       3.200   2.000   0.000  1.00  0.00           C')
        parent = ('\n'.join(lines)+'\n').encode()
        fixed, owners = _environment(parent, self.opts['sites'])
        self.assertEqual(set(owners), {0, 7})
        self.assertEqual(fixed.shape, (10, 3))
        for i, line in enumerate(lines):
            if line.startswith('ATOM') and 3 <= int(line[22:26]) <= 6:
                lines[i] = line[:30] + f'{100+i:8.3f}{-i:8.3f}{i/3:8.3f}' + line[54:]
        hidden = ('\n'.join(lines)+'\n').encode()
        runs = [dict(seed=1, models=[self.model(1), self.model(2)]),
                dict(seed=2, models=[self.model(4)])]
        self.assertNotEqual(hidden, parent)
        self.assertEqual(rank(parent, self.opts, runs), rank(hidden, self.opts, runs))

    def test_rank_requires_two_successful_distinct_seeds_and_ordered_sites(self):
        runs = [dict(seed=1, models=[self.model(1)]), dict(seed=2, models=[])]
        with self.assertRaises(ValueError):
            rank(self.raw, self.opts, runs)
        with self.assertRaises(ValueError):
            rank(self.raw, self.opts, [runs[0], runs[0]])
        runs[1]['models'].append(self.model(1))
        runs[1]['models'][0]['sites'].reverse()
        with self.assertRaises(ValueError):
            rank(self.raw, self.opts, runs)


if __name__ == '__main__':
    unittest.main()

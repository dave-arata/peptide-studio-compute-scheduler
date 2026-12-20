"""Synthetic coordinate records only. No engines, queue, files or GPU required."""
import json
import unittest

from studio_topology import atoms, compare, match_map


def site(serial, name, x, chain='A', number=7, ins='', res='GLY', alt='', occ=1.0,
         hetero=False, element=None, repeat=0, copy=0):
    """Build both sides independently of the Scheduler's PDB parser."""
    element = element or name[0]
    record = 'HETATM' if hetero else 'ATOM  '
    line = (f'{record}{serial:5}  {name:3}{alt:1}{res:>3} {chain:1}{number:4}{ins:1}   '
            f'{x:8.3f}{1.:8.3f}{2.:8.3f}{occ:6.2f}{10.:6.2f}          {element:>2}  ')
    # Designer quality.js atomKey and reports.js siteMap, in file order.
    key = [chain, number, ins, hetero, repeat, name, element, alt, copy]
    return line, dict(key=json.dumps(key, separators=(',', ':')), serial=serial, position=[x, 1., 2.])


def gly(first, offset=0, **identity):
    return [site(first+i, name, offset+x, **identity)
            for i, (name, x) in enumerate([('N', 0.), ('CA', 1.45), ('C', 2.5), ('O', 3.6)])]


def pdb(records):
    return '\n'.join([line for line, _ in records]+['TER', 'END', ''])


def atom_map(records):
    return [entry for _, entry in records]


def check(src, dst, chain='A', header=''):
    return compare(header+pdb(src), atom_map(src), pdb(dst), chain)


class TopologyTest(unittest.TestCase):
    def test_map_validates_exported_identity_and_coordinate_rounding(self):
        src = [site(42, 'SE', -1.23449, 'H', -2, 'B', 'MSE', 'A', hetero=True, element='SE')]
        rows = list(atoms(pdb(src)))
        self.assertEqual(rows[0][0], ('H', -2, 'B', 'MSE', 'SE', 'SE'))
        match_map(rows, atom_map(src))
        with self.assertRaises(ValueError):
            match_map(rows, [])
        for index, wrong in [(0, 'L'), (1, 2), (2, ''), (3, False), (4, 1),
                             (5, 'S'), (6, 'S'), (7, 'B'), (8, 1)]:
            key = json.loads(src[0][1]['key'])
            key[index] = wrong
            with self.subTest(index=index), self.assertRaises(ValueError):
                match_map(rows, [dict(src[0][1], key=json.dumps(key))])
        with self.assertRaises(ValueError):
            match_map(rows, [dict(src[0][1], position=[-1.23451, 1., 2.])])
        with self.assertRaises(ValueError):
            match_map(rows, [dict(src[0][1], serial=77)])

    def test_reordered_atoms_exclusions_hydrogens_and_terminal_oxygen(self):
        src = gly(10, chain='B') + gly(20) + [site(24, 'H', -1.)] + gly(30, 3.82, ins='A')
        src += [site(40, 'O', 10., res='HOH', hetero=True)]
        first = gly(1)
        dst = [first[1], first[0], first[2], first[3], site(5, 'H1', -0.9)]
        dst += gly(6, 3.82, ins='A') + [site(10, 'OXT', 7.4, ins='A')]
        info, mapping = check(src, dst)
        self.assertTrue(info['ok'], info['issues'])
        self.assertEqual([info[k] for k in ('matched', 'excluded', 'missing', 'added')], [8, 5, 0, 2])
        self.assertEqual(mapping, [[i, None, 'excluded'] for i in range(4)] +
                         [[4, 1, 'matched'], [5, 0, 'matched'], [6, 2, 'matched'], [7, 3, 'matched'],
                          [8, None, 'reprotonated']] + [[i, i-4, 'matched'] for i in range(9, 13)] +
                         [[13, None, 'excluded'], [None, 4, 'added'], [None, 9, 'added']])
        self.assertTrue(check(src, gly(1, chain='B'), chain='')[0]['ok'])
        with self.assertRaises(ValueError):
            check(src, dst, chain='C')

    def test_explicit_chemistry_and_unknown_residues_require_review(self):
        for line in ['MODRES TEST GLY A    7  GLY  MODIFIED', 'LINK        N    GLY A   7',
                     'SSBOND   1 CYS A    7    CYS A    8', 'CONECT    1    2']:
            with self.subTest(record=line[:6]):
                self.assertFalse(check(gly(1), gly(1), header=line+'\n')[0]['ok'])
        modified = gly(1, res='MSE')
        self.assertFalse(check(modified, modified)[0]['ok'])

    def test_new_explicit_link_in_prepared_file_requires_review(self):
        src = gly(1)
        for line in ['SSBOND   1 CYS A    7    CYS A    8', 'CONECT    1    4']:
            with self.subTest(record=line[:6]):
                protein = pdb(src).replace('END\n', line+'\nEND\n')
                info, _ = compare(pdb(src), atom_map(src), protein, 'A')
                self.assertFalse(info['ok'])
                self.assertTrue(any('Prepared protein' in issue for issue in info['issues']))

    def test_matching_coordinates_without_ca_are_not_a_valid_protein(self):
        src = gly(1)
        for replacement in [[], [site(2, 'CA', 1.45, element='CA')]]:
            bad = src[:1]+replacement+src[2:]
            info, _ = check(bad, bad)
            self.assertFalse(info['ok'])
            self.assertTrue(any('CA' in issue for issue in info['issues']))

    def test_protein_modification_cannot_be_excluded_like_water_or_another_chain(self):
        chain = gly(1)
        other = gly(10, 3.82, chain='B', res='MSE', hetero=True)
        src = chain + other + [site(20, 'O', 9., number=8, res='HOH', hetero=True)]
        info, mapping = check(src, chain)
        self.assertTrue(info['ok'], info['issues'])
        self.assertEqual(info['excluded'], 5)
        self.assertEqual(mapping[4:], [[i, None, 'excluded'] for i in range(4, 9)])
        terminal = gly(5, 3.82, number=8, res='MSE', hetero=True)
        self.assertFalse(check(chain+terminal, chain)[0]['ok'])
        incomplete = [site(5, 'SE', 3.82, number=8, res='MSE', hetero=True, element='SE')]
        self.assertFalse(check(chain+incomplete, chain)[0]['ok'])

    def test_chain_segments_and_repeated_author_positions_are_not_silently_joined(self):
        first = gly(1)
        second = gly(5, 3.82, ins='A')
        source = pdb(first).split('END')[0]+pdb(second)
        info, _ = compare(source, atom_map(first+second), pdb(first+second), 'A')
        self.assertFalse(info['ok'])
        repeated = first + gly(5, 3.82, res='ALA', repeat=1) + [site(9, 'CB', 5., res='ALA', repeat=1)]
        self.assertFalse(check(repeated, repeated)[0]['ok'])

    def test_noncontiguous_residue_cannot_reappear_after_another_residue(self):
        first = gly(1)
        second = gly(5, 3.82, ins='A')
        mixed = first[:2]+second+gly(1, repeat=1)[2:]
        for src, dst in [(mixed, first+second), (first+second, mixed)]:
            info, _ = check(src, dst)
            self.assertFalse(info['ok'])
            self.assertTrue(any('interleaved' in issue for issue in info['issues']))

    def test_backbone_distance_is_checked_on_both_sides_without_hydrogens(self):
        first = gly(1)
        second = gly(5, 3.82, ins='A')
        gap = first+gly(5, 12., ins='A')
        for src, dst in [(gap, first+second), (first+second, gap)]:
            info, _ = check(src, dst)
            self.assertFalse(info['ok'])
            self.assertTrue(any('peptide' in issue for issue in info['issues']))
        src = first+[site(11, 'H', -0.8)]+second
        dst = first+[site(9, 'H2', -1.), site(10, 'H3', 0.1)]+second
        self.assertTrue(check(src, dst)[0]['ok'])

    def test_alternate_zero_occupancy_and_duplicate_heavy_sites_are_blocked(self):
        for replacement in [site(1, 'N', 0., alt='B'), site(1, 'N', 0., occ=0)]:
            with self.subTest(atom=replacement[0]):
                self.assertFalse(check([replacement]+gly(1)[1:], gly(1))[0]['ok'])
        duplicate = gly(1)+[site(5, 'N', 0., copy=1)]
        self.assertFalse(check(duplicate, gly(1))[0]['ok'])
        self.assertFalse(check(gly(1), duplicate)[0]['ok'])
        for prepared in [gly(1, hetero=True), gly(1, alt='A'), gly(1, occ=0.)]:
            with self.subTest(prepared=prepared[0][0]):
                self.assertFalse(check(gly(1), prepared)[0]['ok'])

    def test_insertion_changes_missing_heavy_atoms_chain_breaks_and_extra_sites(self):
        src = gly(1)+gly(5, 3.82, ins='A')
        for bad in [gly(1)+gly(5, 3.82, ins='B'), gly(1)+gly(5, 3.82, ins='A', chain='B'),
                    src[:-1], src+[site(9, 'CB', 5., ins='A')], src+[site(9, 'OXT', 2.1)]]:
            self.assertFalse(check(src, bad)[0]['ok'])
        gap = gly(1)+gly(5, 12., ins='A')
        self.assertFalse(check(gap, gap)[0]['ok'])
        info, mapping = check(src, src[:-1])
        self.assertEqual(info['missing'], 1)
        self.assertEqual(mapping[-1], [7, None, 'missing'])


if __name__ == '__main__':
    unittest.main()

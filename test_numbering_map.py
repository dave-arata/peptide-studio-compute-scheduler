"""No engine, user queue, cache, installation or network is needed."""
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import studio_designer as worker


def atom(serial, chain, number, insertion=' '):
    return (f'ATOM  {serial:5d}  CA  ALA {chain}{number:4d}{insertion}'
            '      1.000   2.000   3.000  1.00 10.00           C\n')


class NumberingMap(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.task = 'design_numbering'
        self.source = self.root/'record.pdb'
        self.params = dict(peptide=str(self.source))
        self.raw = (''.join(atom(i+1, 'A', i+10, 'B' if i == 2 else ' ') for i in range(10))
                    + atom(11, 'Y', 1)+'ENDMDL\n'+atom(12, 'B', 99)).encode()
        self.source.write_bytes(self.raw)
        # Synthetic alignment tests an offset, an author insertion and reverse
        # IMGT insertion order independently of ANARCII inference.
        sites = [('26', 'FR1'), ('27', 'CDR1'), ('40', 'FR2'), ('56', 'CDR2'),
                 ('70', 'FR3'), ('112B', 'CDR3'), ('112A', 'CDR3'), ('112', 'CDR3'), ('118', 'FR4')]
        self.rows = [dict(index=i, imgt=tag, region=region, kabat=str(i), chothia='')
                     for i, (tag, region) in enumerate(sites, 1)]
        self.chain = dict(id='A', role='Light', chainType='K', ok=True, positions=self.rows,
                          cdrs=[dict(name='CDR1', start=2, end=2), dict(name='CDR2', start=4, end=4),
                                dict(name='CDR3', start=6, end=8)], warnings=['Reported warning'])
        self.reply = dict(engine='ANARCII', version='test',
                          chains=[self.chain, dict(id='Y', ok=False, error='No domain')])
        self.req = worker.inputs(self.task, self.params, self.raw)

    def invoke(self, task=None):
        result = subprocess.CompletedProcess([], 0, stdout=json.dumps(self.reply).encode())
        with patch.object(worker.subprocess, 'run', return_value=result):
            worker.run(task or self.task, self.params, self.root)

    def mapping(self):
        return worker.numbering_map(self.raw, self.req, self.reply)

    def test_publication_keeps_json_and_writes_only_mapped_positions_plus_failures(self):
        self.invoke()
        digest = hashlib.sha256(self.raw).hexdigest()
        record = json.loads((self.root/'design-result.json').read_bytes())
        self.assertEqual(record, dict(kind=self.task, site=None, digest=digest, payload=self.reply))
        with (self.root/'numbering-map.csv').open(encoding='utf8', newline='') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 10)
        self.assertTrue(all(r['input_sha256'] == digest and r['engine'] == 'ANARCII'
                            and r['version'] == 'test' for r in rows))
        self.assertTrue(all(r['status'] == 'numbered' and r['role'] == 'Light' and r['residue'] == 'A'
                            for r in rows[:-1]))
        self.assertEqual([rows[1][k] for k in ('chain', 'author_position', 'observed_index',
                                             'imgt', 'imgt_region', 'kabat', 'chothia')],
                         ['A', '12B', '3', '27', 'CDR1', '2', ''])
        self.assertIn('Reported warning', rows[0]['warnings'])
        self.assertIn('Chothia', rows[0]['warnings'])
        self.assertEqual([r['imgt'] for r in rows[5:8]], ['112B', '112A', '112'])
        self.assertEqual([rows[-1][k] for k in ('status', 'chain', 'warnings', 'imgt')],
                         ['failed', 'Y', 'No domain', ''])

    def test_duplicate_or_disordered_scheme_labels_and_incomplete_conversion(self):
        for field, invalid in [('imgt', '26'), ('kabat', '1'), ('kabat', '0'), ('kabat', 'Z1'),
                               ('chothia', '3'), ('index', 1), ('index', 3), ('index', 2.0),
                               ('region', 'FR4'), ('author', '12A'), ('letter', 'S')]:
            with self.subTest(field=field, invalid=invalid), patch.dict(self.rows[1], {field: invalid}):
                with self.assertRaises(ValueError):
                    self.mapping()
        with patch.dict(self.rows[4], imgt='52'):
            with self.assertRaisesRegex(ValueError, 'out-of-order'):
                self.mapping()

    def test_mismatched_chain_sequence_or_domain_cannot_publish_either_file(self):
        for field, invalid in [('sequence', 'M'*10), ('id', 'Y'), ('chainType', 'H'),
                               ('role', 'Heavy'), ('cdrs', []), ('ok', 1), ('positions', [])]:
            with self.subTest(field=field), patch.dict(self.chain, {field: invalid}):
                with self.assertRaises(ValueError):
                    self.invoke()
                self.assertFalse((self.root/'design-result.json').exists())
                self.assertFalse((self.root/'numbering-map.csv').exists())
        self.req['chains'][0]['sequence'] = 'A'*9
        with self.assertRaisesRegex(ValueError, 'Submitted sequences'):
            self.mapping()

    def test_all_failed_renders_chain_errors_and_escapes_spreadsheet_formulas(self):
        self.reply['chains'][0] = dict(id='A', ok=False, error='=untrusted\ntext')
        rows = list(csv.DictReader(io.StringIO(self.mapping())))
        self.assertEqual([r['chain'] for r in rows], ['A', 'Y'])
        self.assertEqual(rows[0]['warnings'], "'=untrusted text")
        self.assertTrue(all(r['status'] == 'failed' and not r['author_position'] for r in rows))

    def test_other_tasks_do_not_write_numbering_outputs(self):
        self.source.write_text(atom(1, 'A', 1), encoding='ascii')
        self.params['site'] = '1'
        self.reply = {'positions': {}}
        self.invoke('design_relax')
        self.assertTrue((self.root/'design-result.json').is_file())
        self.assertFalse((self.root/'numbering-map.csv').exists())


if __name__ == '__main__':
    unittest.main()

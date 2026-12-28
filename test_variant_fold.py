"""Offline checks for variant identity, output integrity and optional engine routing."""
from contextlib import redirect_stdout
import hashlib
from io import BytesIO, StringIO
import json
from pathlib import Path
import sqlite3
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import call, patch

import studio_variant_fold as fold
from test_topology import pdb, site


ACCESSION = 'P12345'
HEADER = '>sp|P12345|TEST_HUMAN Synthetic fixture OS=Homo sapiens OX=9606 GN=TEST'
FASTA = HEADER + '\nMA\nGT\n'
SOURCE = 'https://rest.uniprot.org/uniprotkb/P12345.fasta'
TEMPLATE = 'https://alphafold.ebi.ac.uk/files/AF-P12345-F1-model_v6.pdb'
REFERENCE = pdb([site(i, 'CA', i, number=i, res=res)
                 for i, res in enumerate(('MET', 'ALA', 'GLY', 'THR'), 1)])
VARIANT = REFERENCE.replace('GLY', 'VAL')


def sha(text):
    return hashlib.sha256(text.encode('ascii')).hexdigest()


def params(**changes):
    return dict(dict(accession=ACCESSION, change='G3V', method=fold.REFINE, digest=sha('MAGT')), **changes)


class ReferenceTests(unittest.TestCase):
    def test_wrapped_reviewed_human_sequence_and_one_based_boundaries(self):
        for change, expected, pos in [('M1A', 'AAGT', 1), ('G3V', 'MAVT', 3), ('T4S', 'MAGS', 4)]:
            with self.subTest(change=change):
                self.assertEqual(fold.reference(params(change=change), FASTA),
                                 ('MAGT', expected, pos, sha('MAGT')))
        self.assertEqual(fold.reference(params(digest=''), FASTA)[-1], sha('MAGT'))
        long_id = 'A0A123B456'
        self.assertEqual(fold.reference(params(accession=long_id), FASTA.replace(ACCESSION, long_id))[0], 'MAGT')

    def test_wrong_accession_isoform_review_status_or_species(self):
        for old, new in [(ACCESSION, 'P12346'), (ACCESSION, 'P12345-2'), ('>sp|', '>tr|'),
                         ('OX=9606', 'OX=10090'), ('OX=9606', 'OX=96060'), (' OX=9606', '')]:
            with self.subTest(replacement=new), self.assertRaisesRegex(ValueError, 'human'):
                fold.reference(params(), FASTA.replace(old, new))

    def test_site_and_digest_must_agree_independently(self):
        for change in ['A3V', 'G5V']:
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, 'residue mismatch'):
                fold.reference(params(change=change), FASTA)
        # Same site, different residue elsewhere in the sequence.
        with self.assertRaisesRegex(ValueError, 'Reference changed'):
            fold.reference(params(), FASTA.replace('\nMA\n', '\nMC\n'))

    def test_oversized_public_response_is_rejected_before_parsing(self):
        with patch('urllib.request.urlopen', return_value=BytesIO(b'A' * 4_000_001)):
            with self.assertRaisesRegex(ValueError, 'too large'):
                fold.read_public(SOURCE)

    def test_invalid_or_concatenated_reference_sequences(self):
        for seq in ['M', 'MAGX', 'MAGT*', 'MAGT\n' + FASTA, 'MAGT' + 'A' * 1597]:
            with self.subTest(length=len(seq)), self.assertRaises(ValueError):
                fold.reference(params(digest=''), HEADER + '\n' + seq)

    def test_output_requires_original_chain_numbering_and_finite_coordinates(self):
        self.assertEqual(len(fold.check_chain(VARIANT, 'MAVT')), 4)
        for model in [REFERENCE, VARIANT.replace('VAL A', 'VAL B'),
                      VARIANT.replace('VAL A   3 ', 'VAL A   3A'),
                      VARIANT.replace('VAL A   3', 'VAL A   8'),
                      VARIANT + site(9, 'CA', 1, number=4, res='THR')[0],
                      VARIANT + site(9, 'CB', float('nan'), number=3, res='VAL')[0]]:
            with self.subTest(model=model), self.assertRaises(ValueError):
                fold.check_chain(model, 'MAVT')


class LocalRunTests(unittest.TestCase):
    def setUp(self):
        self.out = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(redirect_stdout(StringIO()))
        self.enterContext(patch('urllib.request.urlopen', side_effect=AssertionError('Unexpected network access')))
        self.openmm = self.enterContext(patch('studio_designer.require_openmm'))
        self.which = self.enterContext(patch.object(fold.shutil, 'which', return_value=None))
        self.read = self.enterContext(patch.object(fold, 'read_public', return_value=FASTA))
        self.refine = self.enterContext(patch.object(fold, 'refine', return_value=(VARIANT, {})))
        self.launch = self.enterContext(patch.object(fold.subprocess, 'run', side_effect=AssertionError('Unexpected launch')))

    def test_bad_request_fails_before_fetch_or_engine_setup(self):
        for bad in [dict(accession='P12345-2'), dict(accession='P1234'), dict(accession='p12345'),
                    dict(accession='P12345?'), dict(change='G0V'), dict(change='G03V'),
                    dict(change='G3G'), dict(change='G3*'), dict(change='G3V,A2T'),
                    dict(digest='a' * 63), dict(digest='z' * 64), dict(method='unsupported')]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                fold.run(fold.KIND, params(**bad), self.out)
        self.read.assert_not_called()
        self.openmm.assert_not_called()
        self.refine.assert_not_called()
        self.launch.assert_not_called()

    def test_failed_identity_check_stops_before_template_or_prediction(self):
        self.which.return_value = 'colabfold_batch'
        for method in (fold.REFINE, fold.PREDICT):
            with self.subTest(method=method), self.assertRaisesRegex(ValueError, 'Reference changed'):
                fold.run(fold.KIND, params(method=method, digest='0' * 64), self.out)
        self.assertEqual(self.read.call_args_list, [call(SOURCE), call(SOURCE)])
        self.refine.assert_not_called()
        self.launch.assert_not_called()
        self.assertFalse(list(self.out.iterdir()))

    def test_template_provenance_and_verified_result_readback(self):
        self.read.side_effect = [FASTA, REFERENCE]
        fold.run(fold.KIND, params(), self.out)
        self.assertEqual(self.read.call_args_list, [call(SOURCE), call(TEMPLATE)])
        self.openmm.assert_called_once_with(True)
        self.refine.assert_called_once_with(params(), 'MAGT', 3, REFERENCE)
        self.launch.assert_not_called()
        key = 'a' * 32
        db = sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.row_factory = sqlite3.Row
        db.execute('CREATE TABLE jobs(id,kind,state,pct,message,params)')
        db.execute('INSERT INTO jobs VALUES(?,?,?,?,?,?)',
                   (key, fold.KIND, 'Running', 40, 'Working', json.dumps(params())))
        queue = SimpleNamespace(db=lambda: db, folder=lambda row: self.out)
        def read():
            return fold.result(queue, dict(id=key))
        with self.assertRaises(ValueError):
            fold.result(queue, dict(id='bad'))
        self.assertNotIn('text', read())
        db.execute("UPDATE jobs SET state='Complete', pct=100")
        result = read()
        report = result['report']
        self.assertEqual(report['referenceSHA256'], sha('MAGT'))
        self.assertEqual(report['templateSHA256'], sha(REFERENCE))
        self.assertEqual(report['modelSHA256'], sha(result['text']))
        self.assertTrue(result['text'].endswith(VARIANT))
        db.execute('UPDATE jobs SET params=?', (json.dumps(params(change='G3A')),))
        with self.assertRaisesRegex(ValueError, 'changed'):
            read()
        db.execute('UPDATE jobs SET params=?', (json.dumps(params()),))
        (self.out / 'variant.pdb').write_text(REFERENCE, encoding='ascii')
        with self.assertRaisesRegex(ValueError, 'changed'):
            read()

    def test_colabfold_optional_and_size_limited(self):
        with self.assertRaisesRegex(ValueError, 'colabfold_batch'):
            fold.run(fold.KIND, params(method=fold.PREDICT), self.out)
        self.read.assert_not_called()
        self.which.return_value = 'colabfold_batch'
        self.read.return_value = FASTA + 'A' * 597
        with self.assertRaisesRegex(ValueError, '600'):
            fold.run(fold.KIND, params(method=fold.PREDICT, digest=''), self.out)
        self.launch.assert_not_called()
        self.openmm.assert_not_called()

    def test_single_sequence_run_uses_only_local_cpu_and_a_temporary_anonymous_input(self):
        self.which.return_value = 'colabfold_batch'
        def simulate(argv, *, check, cwd, timeout, env):
            self.assertTrue(check)
            self.assertGreater(timeout, 0)
            self.assertEqual(env['CUDA_VISIBLE_DEVICES'], '')
            self.assertEqual(env['JAX_PLATFORMS'], 'cpu')
            self.assertEqual(argv[argv.index('--msa-mode') + 1], 'single_sequence')
            self.assertEqual(argv[argv.index('--num-models') + 1], '1')
            fa, dest = map(Path, argv[-2:])
            self.assertEqual(fa.parent, Path(cwd))
            self.assertEqual(fa.read_text(encoding='ascii'), '>variant\nMAVT\n')
            dest.mkdir()
            (dest / 'variant_unrelaxed_rank_001_model.pdb').write_text(VARIANT, encoding='ascii')
        self.launch.side_effect = simulate
        fold.run(fold.KIND, params(method=fold.PREDICT), self.out)
        self.read.assert_called_once_with(SOURCE)
        self.refine.assert_not_called()
        self.openmm.assert_not_called()
        self.assertEqual({f.name for f in self.out.iterdir()}, {'variant.pdb', 'variant.json'})
        self.assertTrue((self.out / 'variant.pdb').read_text(encoding='ascii').endswith(VARIANT))

    def test_missing_ambiguous_or_wrong_model_never_published(self):
        self.which.return_value = 'colabfold_batch'
        for outputs in [[], [VARIANT, VARIANT], [REFERENCE]]:
            def simulate(argv, **kwargs):
                dest = Path(argv[-1])
                dest.mkdir()
                for i, text in enumerate(outputs):
                    (dest / f'{i}_unrelaxed_rank_001_model.pdb').write_text(text, encoding='ascii')
            self.launch.side_effect = simulate
            with self.subTest(count=len(outputs)), self.assertRaises(ValueError):
                fold.run(fold.KIND, params(method=fold.PREDICT), self.out)
            self.assertFalse(list(self.out.iterdir()))


if __name__ == '__main__':
    unittest.main()

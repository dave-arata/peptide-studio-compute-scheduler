"""The public cofold smoke test exports model inputs without inference or answers."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import studio_cofold_pilot as pilot


class PublicInputs(unittest.TestCase):
    def test_protocol_is_fixed(self):
        spec, = pilot.specs()
        self.assertEqual((spec['id'],spec['env'],spec['resource']), (pilot.KIND,'dock','cpu'))
        pilot.validate(pilot.KIND,dict(protocol=pilot.LABEL))
        for params in [{},dict(protocol='custom'),dict(protocol=pilot.LABEL, file='other.pdb')]:
            with self.assertRaises(ValueError):
                pilot.validate(pilot.KIND,params)

    def test_observed_chain_and_missing_positions(self):
        data = pilot.study.material(pilot.study.protocol())
        seq, positions, gaps = pilot.observed(data['7AWC']['pdb'])
        self.assertEqual(len(seq), 264)
        self.assertEqual(positions, list(range(205,265))+list(range(274,478)))
        self.assertEqual(gaps, [dict(left=264,right=274,missing=list(range(265,274)))])
        rows = data['5KGD']['pdb'].splitlines()
        ca = next(l for l in rows if l[12:16].strip()=='CA')
        self.assertEqual(pilot.observed(ca+'\n'+ca[:21]+'B'+ca[22:]), ('E',[32],[]))
        for value in [ca+'\n'+ca, ca[:17]+'UNK'+ca[20:], rows[0], ca[:26]+'A'+ca[27:]]:
            with self.assertRaises(ValueError):
                pilot.observed(value)

    def test_commands_are_paired_and_offline(self):
        cmd = pilot.commands('6JVF_VHS')
        self.assertEqual(cmd['boltz'].replace('results/plain','results/potentials')+' --use_potentials',
                         cmd['potentials'])
        for line in cmd.values():
            self.assertIn('--seed 149', line)
            self.assertNotRegex(line,r'(?i)affinity|server|template|https?://')

    @unittest.skipUnless(importlib.util.find_spec('rdkit'),'Requires the docking environment')
    def test_job_has_no_reference_or_network_dependency(self):
        source = pilot.study.STUDY
        with tempfile.TemporaryDirectory() as tmp:
            base, out = Path(tmp), Path(tmp)/'out'
            # Supply only the public input archive and the protocol. There is no answer file.
            for name in ('inputs.json.gz','panel.json'):
                (base/name).write_bytes((source/name).read_bytes())
            with patch.object(pilot.study,'STUDY',base), patch('socket.socket.connect',side_effect=AssertionError), \
                    patch('subprocess.Popen',side_effect=AssertionError):
                pilot.run(pilot.KIND, dict(protocol=pilot.LABEL), out)
                files = pilot.build()
            self.assertEqual(files, {p.relative_to(out).as_posix():p.read_bytes() for p in out.rglob('*') if p.is_file()})
            manifest = json.loads(files.pop('manifest.json'))
            self.assertTrue(manifest['exportOnly'])
            self.assertEqual(manifest['files'], {k:pilot.sha(v) for k,v in files.items()})
            self.assertEqual(len(files), 9)
            self.assertIn('265–273', files['README.md'].decode())
            self.assertNotRegex(b''.join(files.values()).decode(),r'5KGD|4C9X|1NDW|7AWC|ATOM +[0-9]')
            self.assertEqual([c['sequenceLength'] for c in manifest['cases']], [277,154,349,264])
            for c in manifest['cases']:
                fasta = files[c['inputs']['chai']].decode().splitlines()
                yaml = files[c['inputs']['boltz']].decode().splitlines()
                self.assertEqual(fasta,[">protein|name=A",fasta[1],">ligand|name=B",c['smiles']])
                self.assertEqual(pilot.sha(fasta[1].encode()), c['sequenceSha256'])
                self.assertEqual(len(fasta[1]), c['sequenceLength'])
                self.assertEqual(yaml,['version: 1','sequences:','  - protein:','      id: A',
                                       f'      sequence: "{fasta[1]}"','      msa: empty',
                                       '  - ligand:','      id: B',f'      ccd: "{c["ccd"]}"'])


if __name__ == '__main__':
    unittest.main()

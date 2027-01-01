"""Offline tests. All model outputs are synthetic. Never run Colab or install dependencies."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch
import warnings
import zipfile

import studio_boltz_colab as bridge


class ColabExport(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.inputs = {'8Z3J': b'version: 1\n', '9EHA': b'version: 1\n# B\n'}
        self.options = self.inputs, ('plain', 'potentials'), 149, 2

    def notebook(self, directory='request', options=None):
        path = bridge.export(self.root/directory, *(options or self.options))
        self.assertEqual(path.name, 'boltz.ipynb')
        cells = json.loads(path.read_bytes())['cells']
        for cell in cells[1:]:
            self.assertEqual(cell['outputs'], [])
            self.assertIsNone(cell['execution_count'])
            compile(''.join(cell['source']), 'cell', 'exec')
        return [''.join(cell['source']) for cell in cells]

    def simulate(self, directory='job', options=None, scores=(.93,.79)):
        src = self.notebook(directory, options)
        folder = self.root/directory
        calls = []
        def simulated(cmd, check):
            self.assertTrue(check)
            self.assertEqual(Path(cmd[1]).read_bytes(), bridge.CLI.read_bytes().replace(b'\r\n',b'\n'))
            stem = Path(cmd[2]).stem
            self.assertEqual(Path(cmd[2]).read_bytes(), (options or self.options)[0][stem])
            target = Path(cmd[3])/'results'/'predictions'/stem
            target.mkdir(parents=True)
            calls.append((stem,cmd[4:]))
            for i,score in enumerate(scores):
                name = stem+'_model_'+str(i)
                (target/(name+'.cif')).write_bytes(('data_'+name+'\n_atom_site.id 1\n').encode())
                (target/('confidence_'+name+'.json')).write_text(json.dumps({'confidence_score':score}))
        state = {}
        with patch('subprocess.run',side_effect=simulated), patch('tempfile.mkdtemp',return_value=str(folder)), \
                patch('importlib.metadata.version',return_value='2.16.2'), redirect_stdout(io.StringIO()):
            exec(src[2],state)
        self.assertEqual(state['result_path'].name,'boltz-results.zip')
        self.assertFalse((folder/'working.zip').exists())
        return state['result_path'], calls

    def test_paired_deterministic_roundtrip(self):
        path, commands = self.simulate()
        again,_ = self.simulate('other')
        self.assertEqual(path.read_bytes(),again.read_bytes())
        self.assertEqual((path.parent/'boltz.ipynb').read_bytes(),(again.parent/'boltz.ipynb').read_bytes())
        self.assertNotIn(str(self.root), (path.parent/'boltz.ipynb').read_text())
        self.assertIn('boltz-community==2.16.2', (path.parent/'boltz.ipynb').read_text())
        expected = ['--accelerator','gpu','--seed','149','--samples','2']
        self.assertEqual(commands,[(s,expected+suffix) for s in sorted(self.inputs)
                                   for suffix in ([],['--potentials'])])
        models = bridge.load(path,*self.options)
        self.assertEqual(len(models),4)
        for (stem,arm),raw in models.items():
            self.assertIn(arm,self.options[1])
            self.assertIn((stem+'_model_0').encode(),raw)
        with zipfile.ZipFile(path) as z:
            self.assertEqual(len(z.namelist()),5)
            self.assertFalse(any(k.endswith(('.yaml','.py','.npz')) for k in z.namelist()))

    def test_single_docking_target(self):
        options = {'docking':b'version: 1\n'},('potentials',), 7, 1
        path,calls = self.simulate(options=options,scores=(.51,))
        self.assertEqual(calls,[('docking',['--accelerator','gpu','--seed','7','--samples','1','--potentials'])])
        self.assertEqual(list(bridge.load(path,*options)),[('docking','potentials')])

    def test_no_complete_zip_if_model_order_or_count_is_wrong(self):
        for i,scores in enumerate([(.5,.95),(.9,),(.9,-1),(.8,float('nan'))]):
            with self.assertRaises(ValueError):
                self.simulate('fail'+str(i),scores=scores)
            self.assertFalse((self.root/('fail'+str(i))/'boltz-results.zip').exists())

    def test_mismatched_request_and_invalid_fields_rejected(self):
        path,_ = self.simulate()
        targets,arms,seed,samples=self.options
        for b in [({},arms,seed,samples),({'../file':b'a'},arms,seed,samples),
                  (targets,('plain','plain'),seed,samples),(targets,arms,True,samples),
                  (targets,arms,seed,0),(targets,('upload',),seed,samples)]:
            with self.assertRaises(ValueError):
                bridge.export(self.root/'fail',*b)
        for b in [(targets,arms,150,2),(targets,arms,149,1),(targets,('plain',),149,2),
                  ({**targets,'8Z3J':b'changed'},arms,149,2)]:
            with self.assertRaises(ValueError): bridge.load(path,*b)
        with patch.object(bridge,'CLI',path), self.assertRaises(ValueError):
            bridge.load(path,*self.options)

    def test_refuse_extra_paths_duplicates_link_missing_and_tampered_models(self):
        path,_ = self.simulate()
        with zipfile.ZipFile(path) as z:
            entries = [(name,z.read(name)) for name in z.namelist()]
        model,data=entries[0]
        link=zipfile.ZipInfo(model)
        link.external_attr=(stat.S_IFLNK|0o777)<<16
        wrong=entries[:-1]
        bogus=b'no structural data'
        for i,altered in enumerate([
                entries+[('../unrelated',b'data')],entries+[entries[0]],entries[1:],
                [(link,data)]+entries[1:],[(model,data+b'x')]+entries[1:],wrong]):
            other = self.root/('case'+str(i)+'.zip')
            with warnings.catch_warnings(), zipfile.ZipFile(other,'w') as z:
                warnings.simplefilter('ignore',UserWarning)
                for k,v in altered:z.writestr(k,v)
            with self.assertRaises(ValueError):bridge.load(other,*self.options)
        for mutate in [lambda x:x['results'][model].update(scores=[.2,.5]),
                       lambda x:x['results'][model].update(sha256=hashlib.sha256(bogus).hexdigest()),
                       lambda x:x['request'].update(seed=True),
                       lambda x:x.update(other='data')]:
            info=json.loads(entries[-1][1])
            mutate(info)
            other=self.root/'manifest.zip'
            with zipfile.ZipFile(other,'w') as z:
                for k,v in entries[:-1]:
                    if k==model and info['results'][k]['sha256']==hashlib.sha256(bogus).hexdigest():v=bogus
                    z.writestr(k,v)
                z.writestr('manifest.json',bridge._encoded(info))
            with self.assertRaises(ValueError):bridge.load(other,*self.options)


if __name__ == '__main__':
    unittest.main()

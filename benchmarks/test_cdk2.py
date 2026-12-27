"""Offline reference, audit, screening, and holdout tests. No simulation launches."""
from pathlib import Path
import json
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

try:
    import numpy as np
    from rdkit import Chem
except ModuleNotFoundError as exc:
    if __name__ == '__main__':
        raise SystemExit('Use the optional docking Python.') from exc
    raise unittest.SkipTest('Optional docking tools required.') from exc

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cdk2_panel as panel
import evaluate
import recover


class CDK2Tests(unittest.TestCase):
    def test_queries_exclude_observed_poses(self):
        requests = panel.requests_for_panel()
        self.assertEqual(len(requests), 4)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for path in panel.DATA.glob('*'):
                if path.suffix == '.pdb' or path.name.endswith('-input.mol'):
                    shutil.copyfile(path, root/path.name)
            for request in requests:
                receptor = request['title']
                s = request['settings']
                source = s['name']
                self.assertEqual(request, recover.submit(receptor, source, root, panel.ANCHORS))
                self.assertNotIn('HETATM', request['pdb'])
                self.assertFalse(s['reference'])
                self.assertEqual(s['geometry'], 'generate')
                self.assertEqual(s['center'], recover.submit(receptor, receptor, root, panel.ANCHORS)['settings']['center'])
                query = Chem.MolFromMolBlock(s['ligand'])
                ref = Chem.MolFromMolFile(str(panel.DATA/(source+'-reference.mol')))
                self.assertEqual(Chem.MolToSmiles(query), Chem.MolToSmiles(ref))
                self.assertFalse(query.GetConformer().Is3D())
                self.assertTrue(ref.GetConformer().Is3D())

    def test_fit_and_corruption(self):
        a, b = [(panel.DATA/(r+'.pdb')).read_text() for r in panel.CASES]
        rot, off, rms = evaluate.protein_fit(a, b, panel.SITES)
        inv, shift, _ = evaluate.protein_fit(b, a, panel.SITES)
        self.assertTrue(np.allclose(rot @ inv, np.identity(3)))
        self.assertTrue(np.allclose(off @ inv + shift, 0))
        self.assertAlmostEqual(float(np.linalg.det(rot)), 1)
        self.assertGreater(rms, 0)
        with self.assertRaises(ValueError):
            evaluate.protein_fit(a, b.replace(' CA ', ' XX ', 1), panel.SITES)
        with tempfile.TemporaryDirectory() as tmp:
            data = Path(tmp)/'fixtures'
            shutil.copytree(panel.DATA, data)
            with patch.object(panel, 'DATA', data):
                (data/'1E1V-input.mol').write_bytes(b'changed')
                with self.assertRaisesRegex(ValueError, 'checksum'):
                    panel.requests_for_panel()

    def test_raw_results_and_counts(self):
        data = panel.audit(panel.HERE/'results')
        self.assertEqual(len(data['cases']), 4)
        for c in data['cases']:
            self.assertEqual([s['seed'] for s in c['searches']], [127, 811])
            self.assertEqual(c['method'], 'redock' if c['receptor']==c['ligand'] else 'crossdock')
            for run in c['searches']:
                self.assertTrue(run['inside_box'])
                ps = [p for p in c['poses'] if p['seed']==run['seed']]
                self.assertEqual(run['modes'], len(ps))
                self.assertEqual(run['first_hit'], next((p['rank'] for p in ps if p['recovered']), None))
                self.assertEqual(run['top5_hit'], any(p['recovered'] for p in ps[:5]))
                self.assertEqual(run['rank1_hit'], ps[0]['recovered'])
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)/'results'
            shutil.copytree(panel.HERE/'results', folder)
            path = folder/'1E1V-1E1X.json'
            record = json.loads(path.read_bytes())
            record['poses'][0]['clashPairs'] += 1
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, 'contact count'):
                panel.audit(folder)


if __name__ == '__main__':
    unittest.main()

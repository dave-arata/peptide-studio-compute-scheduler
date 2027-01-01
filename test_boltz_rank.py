"""Regression checks using synthetic mmCIF coordinates. No Boltz or Chai weights are required."""
from importlib.util import find_spec
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import venv

import studio_boltz_rank as co
import studio_ligand as vina
import studio_queue as q
from test_ligand import control, ETHANOL


ROOT = Path(__file__).resolve().parent
SAMPLE = ROOT/'molecule-examples/1L2Y.pdb'
DOCK = all(find_spec(p) for p in ('numpy','rdkit','gemmi'))


def receptor():
    return SAMPLE.read_text().split('ENDMDL')[0]+'END\n'


def synthetic(seq, ca, names, elements, xyz, component='LIG1'):
    """Known rigid transform, independent of serialization order."""
    def line(chain, pos, res, name, element, point):
        x, y, z = point
        return f'{chain} {pos} {res} {name} {element} {y+12:.5f} {z-3:.5f} {x+2:.5f}'
    cols = 'label_asym_id label_seq_id label_comp_id label_atom_id type_symbol Cartn_x Cartn_y Cartn_z'.split()
    rows = ['data_simulated','loop_']+['_atom_site.'+s for s in cols]
    three = {v:k for k,v in co.AA.items()}
    for j, (a, point) in enumerate(zip(seq, ca), 1):
        rows.append(line('A', j, three[a], 'CA', 'C', point))
    for name, el, point in reversed(list(zip(names, elements, xyz))):
        rows.append(line('B', '.', component, name, el, point))
    return ('\n'.join(rows)+'\n').encode()


@unittest.skipUnless(DOCK, 'Run with the docking environment.')
class Agreement(unittest.TestCase):
    def setUp(self):
        self.mol = co._ligand(ETHANOL)
        self.seq, self.ca = co._trace(vina._protein(receptor(), ['A']))
        self.xyz = self.mol.GetConformer().GetPositions()
        self.info = dict(smiles='CCO',chains=['A'],flexible=False)
        self.poses = [dict(mol=ETHANOL,rank=1,seed=123,score=-3,clashPairs=1)]
        self.raw = synthetic(self.seq,self.ca,['C1','C2','O1'],'CCO',self.xyz)

    def evaluate(self, raw, engine='Boltz-2'):
        return co._compare(self.info,self.mol,self.seq,self.ca,self.poses,raw,engine)

    def test_providers_use_their_own_names_and_no_ligand_fit(self):
        for engine, names, residue in [('Boltz-2',['C1','C2','O1'],'LIG1'),
                                       ('Chai-1',['C1_1','C2_1','O1_1'],'LIG2')]:
            for delta in [0, 12]:
                raw = synthetic(self.seq,self.ca,names,'CCO',self.xyz+[0,delta,0],residue)
                r = self.evaluate(raw,engine)
                self.assertEqual(r['atomMap'], names)
                self.assertLess(r['fit'], .0001)
                self.assertAlmostEqual(r['poses'][0]['agreement'], delta, 4)
                self.assertEqual(r['predictionSha256'],co.sha(raw))
                self.assertEqual(r['poses'][0]['poseSha256'],co.sha(ETHANOL.encode()))
                json.dumps(r,allow_nan=False)

    def test_reject_wrong_structure_atom_map_and_geometry(self):
        for other in [
            self.raw.replace(b'A 1 ASN ', b'A 1 ALA '),
            self.raw.replace(b'B . LIG1',b'C . LIG1'),
            self.raw.replace(b'O1 O',b'O1 S'),
            self.raw.replace(b'C1 C',b'C2 C'),
            self.raw.replace(b'O1 O',b'O9 O'),
            self.raw+self.raw,
            synthetic(self.seq,self.ca,['C1','C2','O1'],'CCO',self.xyz[[1,0,2]]),
            synthetic(self.seq,self.ca,['C1','C2','O1'],'CCO',self.xyz*0),
        ]:
            self.assertNotEqual(other,self.raw)
            with self.assertRaises((ValueError,RuntimeError)):
                self.evaluate(other)
        with self.assertRaises(ValueError):
            self.evaluate(self.raw,'Guess')

    def test_symmetry_stable_ties_and_separate_seed_ranks(self):
        from rdkit import Chem
        import numpy as np
        mol = Chem.MolFromSmiles('CCC')
        conf = Chem.Conformer(3)
        for i, p in enumerate([(0.,0.,0.),(1.5,0.,0.),(2.,1.4,0.)]):
            conf.SetAtomPosition(i,p)
        mol.AddConformer(conf)
        self.info['smiles'] = 'CCC'
        self.mol = mol
        self.xyz = conf.GetPositions()
        block = Chem.MolToMolBlock(mol)
        newer = Chem.Mol(mol)
        for i,point in enumerate(self.xyz):
            newer.GetConformer().SetAtomPosition(i,point+[0,0,3.5])
        self.poses = [dict(mol=Chem.MolToMolBlock(newer) if i==0 else block,seed=123 if i<2 else 22,
                           rank=2 if i==1 else 1,score=-5) for i in range(3)]
        names = co._names(mol,'CCC','Boltz-2')
        raw = synthetic(self.seq,self.ca,names,'CCC',np.flip(self.xyz,axis=0))
        r = self.evaluate(raw)
        self.assertEqual(r['symmetries'],2)
        self.assertEqual([(p['seed'],p['rank'],p['agreementRank'],p['overallRank']) for p in r['poses']],
                         [(123,2,1,1),(22,1,1,2),(123,1,2,3)])
        self.assertAlmostEqual(r['poses'][0]['agreement'],0)
        self.assertAlmostEqual(r['poses'][2]['agreement'],3.5)

    def test_reject_inverted_stereo_and_disconnected_ligand(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        mol = Chem.AddHs(Chem.MolFromSmiles('F[C@H](Cl)Br'))
        self.assertEqual(AllChem.EmbedMolecule(mol,randomSeed=10),0)
        mol = Chem.RemoveHs(mol)
        xyz = mol.GetConformer().GetPositions()
        co._check_geometry(mol,xyz)
        with self.assertRaisesRegex(ValueError,'stereocenter'):
            co._check_geometry(mol,-xyz)
        with self.assertRaises(ValueError):
            co._ligand(Chem.MolToMolBlock(Chem.MolFromSmiles('CC.CC')))

    def test_backbone_breaks_and_wrong_job(self):
        pdb = vina._protein(receptor(), ['A'])
        with self.assertRaisesRegex(ValueError,'break'):
            co._trace('\n'.join(s for s in pdb.splitlines() if s[22:26].strip()!='3'))
        with self.assertRaises(ValueError):
            co.prepare(q,'invalid')


def _real():
    """Exercise Designer receipts and Vina in an isolated Scheduler only."""
    import studio_dispatch
    assert q.ROOT == Path.cwd() == ROOT and (ROOT/'isolated').exists()
    assert q.HOME.is_relative_to(ROOT) and not q.HOME.exists()
    data = control(receptor())
    with patch.object(q,'wake'):
        job = vina.request(q,data)['id']
        with unittest.TestCase().assertRaises(ValueError):
            co.prepare(q,job)
        q.change('release',job)
        studio_dispatch.dispatch()
    with q.db() as conn:
        row=co.link.one(conn,job)
    if row['state']!='Complete':
        log=q.folder(row)/'task.log'
        raise AssertionError((row['state'],row['message'],log.read_text(encoding='utf8')[-850:] if log.is_file() else 'no log'))
    result = vina.request(q,dict(data, action='result',job=job))
    prep = co.prepare(q,job,'A')
    assert prep['revision'] == 3 and prep['id']==job and prep['smiles']=='CCO'
    assert prep['poseCount'] == len(result['poses']) and prep['length']==20
    assert 'Ethanol' not in prep['yaml'] and 'ATOM' not in prep['yaml'] and 'reference' not in prep['yaml']
    assert 'smiles: "CCO"' in prep['yaml'] and prep['yamlSha256']==co.sha(prep['yaml'].encode())
    pose = result['poses'][-1]
    coords = co._ligand(pose['mol']).GetConformer().GetPositions()
    sequence, ca = co._trace(vina._protein(data['pdb'],['A']))
    fixture = synthetic(sequence,ca,['C1','C2','O1'],'CCO',coords)
    model = ROOT/'simulated.cif'
    model.write_bytes(fixture)
    out = co.rank(q,job,model)
    assert out['predictionSha256']==co.sha(fixture)
    assert out['poses'][0]['agreement']<.001 and out['fit']<.001
    assert {p['seed'] for p in out['poses']} == {123,234}
    assert all(len(p['poseSha256'])==64 for p in out['poses'])
    assert out['yamlSha256']==prep['yamlSha256'] and 'yaml' not in out
    assert {p['poseSha256'] for p in out['poses']} == {co.sha(p['mol'].encode()) for p in result['poses']}
    with unittest.TestCase().assertRaises(ValueError):
        co.prepare(q,job,'Z')
    with q.db() as conn:
        row=co.link.one(conn,job)
    (q.folder(row)/'poses.sdf').write_text('tampered')
    with unittest.TestCase().assertRaises(ValueError):
        co.rank(q,job,model)
    print('Vina integration, synthetic CIF, verified',len(out['poses']),'poses across two seeds and rejected edits.')


def integration(env, main):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        (root/'isolated').touch()
        for f in ROOT.glob('*.py'):
            shutil.copyfile(f,root/f.name)
        (root/'molecule-examples').mkdir()
        shutil.copyfile(SAMPLE,root/'molecule-examples'/SAMPLE.name)
        shutil.copyfile(ROOT/'ethanol-test.sdf',root/'ethanol-test.sdf')
        venv.EnvBuilder(with_pip=False).create(root/'.dockenv')
        packages = [env.resolve()/'Lib/site-packages', main.resolve()/'Lib/site-packages']
        (root/'.dockenv/Lib/site-packages/engine.pth').write_text(''.join(str(p)+'\n' for p in packages))
        shutil.copyfile(env/'Scripts/vina.exe',root/'.dockenv/Scripts/vina.exe')
        subprocess.run([sys.executable,'-B','-X','utf8','test_boltz_rank.py','--isolated'],cwd=root,
                       timeout=180,check=True)


if __name__=='__main__':
    if sys.argv[1:2]==['--vina']:
        env = Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'.dockenv'
        integration(env, Path(sys.argv[3]) if len(sys.argv)>3 else env.parent/'.venv')
    elif sys.argv[1:]==['--isolated']:
        _real()
    else:
        unittest.main()

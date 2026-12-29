"""Offline checks. Optional --vina, --vinardo, --rescore or --flex followed by a 1L2Y PDB runs a tiny synthetic CPU control."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import venv

import studio_ligand as lig
import studio_pdb
import studio_queue as q

SOURCE=Path(__file__).resolve().parent
ETHANOL=(SOURCE/'ethanol-test.sdf').read_text(encoding='ascii').split('$$$$')[0]
MOCK="""ATOM      1  N   ALA A   1       1.242   2.004   1.122  1.00 20.00           N
ATOM      2  CA  ALA A   1       0.048   2.816   1.436  1.00 20.00           C
ATOM      3  C   ALA A   1       0.216   3.477   2.789  1.00 20.00           C
ATOM      4  O   ALA A   1       1.342   3.640   3.253  1.00 20.00           O
HETATM    5  O   HOH B   5      -1.212   0.144   4.003  1.00 20.00           O
END
"""


def control(pdb=MOCK):
    return dict(action='submit',title='Synthetic ethanol check',revision=3,lineage='c'*64,pdb=pdb,
                target='local',settings=dict(name='Ethanol',chains=['A'],ligand=ETHANOL,center=[0,0,0],
                size=[16,16,16],seeds=[123,234],exhaustiveness=1,modes=3,energy_range=5,reference=True,
                geometry='keep'))


class TestLigand(unittest.TestCase):
    def test_validation(self):
        data=control()['settings']
        lig._validate(data)
        for bad in ({'chains':[]},{'chains':['A','A']},{'seeds':[2,2]},{'seeds':[0]},
                    {'exhaustiveness':True},{'energy_range':float('nan')},{'center':[0,0]},
                    {'size':[60]*3},{'geometry':'generate'},{'ligand':ETHANOL+'$$$$\n'},
                    {'modes':16},{'name':'bad\nname'}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                lig._validate(dict(data,**bad))

    def test_scoring(self):
        s=control()['settings']
        lig._validate(dict(s,scoring='vinardo'))
        with self.assertRaises(ValueError):
            lig._validate(dict(s,scoring='other'))
        p=lig._values(s,Path('test'))
        self.assertNotIn('scoring',p)
        self.assertEqual(lig.dock.scoring_args(p),[])
        p=lig._values(dict(s,scoring='vinardo'),Path('test'))
        self.assertEqual(lig.dock.scoring_args(p),['--scoring','vinardo'])
        with self.assertRaises(ValueError):
            lig.dock.scoring_args(dict(p,scoring='--unsafe'))

    def test_fixed_protocol(self):
        s=dict(control()['settings'],rescore=lig.RESCORE)
        lig._validate(s)
        for bad in [{'rescore':'wrong'},{'rescore':None},{'scoring':'vinardo'},{'flex':['A:1']}]:
            with self.assertRaises(ValueError):
                lig._validate(dict(s,**bad))
        with self.assertRaises(ValueError):
            lig._verify_fixed(dict(poses=[dict(vinardoRank=1)],engine={}),None,{})
        self.assertEqual(lig._ranks([-3.,-8.,-8.]),[3,1,2])

    def test_fixed_receipt(self):
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)
            s=dict(control()['settings'],rescore=lig.RESCORE)
            (out/'target.pdbqt').write_bytes(b'fixed receptor')
            files={'target.pdbqt':lig.sha(b'fixed receptor')}
            for seed in s['seeds']:
                path=out/f'jobs/R00001_L00001_{seed}/result.pdbqt'
                path.parent.mkdir(parents=True)
                path.write_text(''.join(f'MODEL {i}\nREMARK VINA RESULT: -5\nROOT\n'+
                    'ATOM      1  H   LIG A   1       1.242   2.004   1.122  HD\nENDROOT\nENDMDL\n'
                    for i in [1,2]))
            import studio_vina_compare
            log=[]
            def stub(exe,args,folder,timeout):
                self.assertIn('--score_only',args)
                self.assertIn('--autobox',args)
                self.assertEqual(args[args.index('--scoring')+1],'vinardo')
                stripped=(folder/'pose.pdbqt').read_text()
                self.assertIn(' HD',stripped)
                self.assertNotIn('MODEL',stripped)
                self.assertNotIn('REMARK',stripped)
                log.append(args)
                return 'Estimated Free Energy of Binding : '+str([-6,-8,-10,-3][len(log)-1])
            with patch.object(studio_vina_compare,'_execute',stub):
                rows=lig._fixed_rows(out,s)
            self.assertEqual([r['vinardoRank'] for r in rows],[2,1,1,2])
            (out/lig.RECEIPT).write_bytes(lig._receipt(rows,files,'3'*64))
            result=dict(poses=rows,files=files,engine={'rescore':lig.RESCORE,'vina_sha256':'3'*64})
            lig._verify_fixed(result,out,s)
            for name,bad in [('vinardoRank',1),('vinardoScore',-6.5),('pdbqtSha256','5'*64)]:
                old=rows[0][name]
                rows[0][name]=bad
                with self.assertRaises(ValueError):
                    lig._verify_fixed(result,out,s)
                rows[0][name]=old
            (out/'pause.request').touch()
            self.assertIsNone(lig._fixed_rows(out,s))
            self.assertTrue((out/'paused').exists())

    def test_receptor(self):
        self.assertNotIn('HETATM',lig._protein(MOCK,['A']))
        pair=MOCK.split('HETATM')[0]+MOCK.replace('ALA A','ALA B').replace('      1 ','      7 ').replace(
            '      2 ','      8 ').replace('      3 ','      9 ').replace('      4 ','     10 ')
        self.assertEqual(lig._protein(pair,['A','B']).count('TER'),2)
        for bad in [MOCK.replace(' CA  ALA',' CA AALA'),MOCK.replace('ALA A','ALA B'),
                    MOCK+'CONECT    4    5\n',MOCK.replace('ALA A','UNK A')]:
            with self.assertRaises(ValueError):
                lig._protein(bad,['A'])

    def test_held_vinardo_matches_snapshot(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            binary=root/'vina.exe'
            binary.touch()
            with patch.object(q,'HOME',root),patch.object(studio_pdb,'CACHE',root/'structures'),\
                 patch.dict(q.PY,dock=Path(sys.executable)),patch.object(lig.dock,'VINA',binary),patch.object(q,'wake'):
                data=control()
                data['settings']['scoring']='vinardo'
                job=lig.request(q,data)
                self.assertIn('Vinardo',job['name'])
                with q.db() as c:
                    row=lig.link.one(c,job['id'])
                    p=json.loads(row['params'])
                self.assertEqual(p['scoring'],'vinardo')
                lig.inputs(p)
                with self.assertRaises(ValueError):
                    lig.inputs(dict(p,scoring='vina'))
                self.assertNotEqual(lig.request(q,control())['id'],job['id'])

    def test_hold_bind_and_retry(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            binary=root/'vina.exe'
            binary.touch()
            with patch.object(q,'HOME',root),patch.object(studio_pdb,'CACHE',root/'structures'),\
                 patch.dict(q.PY,dock=Path(sys.executable)),patch.object(lig.dock,'VINA',binary),patch.object(q,'wake') as wake:
                data=control()
                job=lig.request(q,data)
                self.assertEqual(job['state'],'Held')
                self.assertEqual(job['id'],lig.request(q,data)['id'])
                history=lig.request(q,dict(data,action='list'))
                self.assertEqual(history['jobs'],[job])
                self.assertIn('local',[v['id'] for v in history['devices']])
                self.assertEqual(lig.request(q,dict(data,action='list',revision=4))['jobs'],[])
                with self.assertRaises(ValueError):
                    lig.request(q,dict(data,action='result',job=job['id']))
                with q.db() as c:
                    row=lig.link.one(c,job['id'])
                    params=json.loads(row['params'])
                general=dict(data,action='history',identity=row['identity'],digest=row['digest'])
                self.assertEqual(lig.link.execute(q,general),[])
                self.assertEqual(q.view()['items'][0]['kind'],'dock_vina')
                self.assertTrue(lig.link.before(q,job['id'],params))
                with self.assertRaisesRegex(ValueError,'PDBQT'):
                    lig.standalone(q,dict(row,params=params))
                with self.assertRaises(ValueError):
                    lig.link.before(q,job['id'],dict(params,seeds='45'))
                wake.assert_not_called()
                q.change('cancel',job['id'])
                retry=lig.request(q,data)
                self.assertNotEqual(retry['id'],job['id'])
                Path(params['ligand_file']).write_text('changed')
                with self.assertRaises(ValueError):
                    lig.link.before(q,retry['id'],params)


def integration(source,pdb,env,flexible=False,scoring='vina',rescore=False):
    """Use an isolated Scheduler with copied source and a disposable venv, no live queue."""
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        for path in source.glob('*.py'):
            if path.name.startswith('studio_') or path.name in ('gpu.py','pc_link.py','worker.py','interactive_idle.py'):
                shutil.copyfile(path,root/path.name)
        shutil.copyfile(__file__,root/'test_ligand.py')
        shutil.copyfile(SOURCE/'ethanol-test.sdf',root/'ethanol-test.sdf')
        shutil.copyfile(pdb,root/'test.pdb')
        venv.EnvBuilder(with_pip=False).create(root/'.dockenv')
        packages=[env/'Lib/site-packages',source/'.venv/Lib/site-packages']
        (root/'.dockenv/Lib/site-packages/engine.pth').write_text(''.join(str(path)+'\n' for path in packages))
        shutil.copyfile(env/'Scripts/vina.exe',root/'.dockenv/Scripts/vina.exe')
        subprocess.run([sys.executable,'-B','-X','utf8','-c','flexible='+str(flexible)+'\nscoring='+repr(scoring)+'\nrescore='+str(rescore)+'\n'+PROOF],
                       cwd=root,check=True,timeout=180)


PROOF="""
from test_ligand import *
import studio_dispatch as dispatch
assert q.ROOT==Path.cwd() and q.HOME.is_relative_to(Path.cwd())
data=control(Path('test.pdb').read_text().split('ENDMDL')[0]+'END\\n')
if scoring!='vina':data['settings']['scoring']=scoring
if rescore:data['settings']['rescore']=lig.RESCORE
if flexible:data['settings']['flex']=['A:6','A:2']
with patch.object(q,'wake') as wake:
    item=lig.request(q,data)
    key=item['id']
    assert item['state']=='Held' and not wake.called
    q.change('release',key)
    tick=dispatch.tick
    def request_pause(active):
        pending=tick(active)
        if active and not request_pause.sent:
            q.change('pause',key)
            request_pause.sent=True
            return tick(active)
        return pending
    request_pause.sent=False
    with patch.object(dispatch,'tick',request_pause):
        dispatch.dispatch()
    assert q.view()['items'][0]['state']=='Paused',q.view()['items'][0]['message']
    q.change('release',key)
    dispatch.dispatch()
with q.db() as c:
    row=lig.link.one(c,key)
out=q.folder(row)
assert row['state']=='Complete',(row['message'],(out/'task.log').read_text(encoding='utf8')[-1700:])
result=lig.request(q,dict(data,action='result',job=key))
item=dict(row,params=json.loads(row['params']))
if rescore:
    assert result['engine']['rescore']==lig.RESCORE
    for seed in data['settings']['seeds']:
        poses=[p for p in result['poses'] if p['seed']==seed]
        assert [p['vinardoRank'] for p in poses]==lig._ranks([p['vinardoScore'] for p in poses])
    try:lig.standalone(q,item)
    except ValueError:pass
    else:raise AssertionError('Invalid duplicate lost its rescoring protocol.')
else:
    lig.standalone(q,item)
    assert item['params']['peptide']==lig.screen.FILE
    assert item['params']['ligand_file'].endswith('.pdbqt')
q.validate(q.catalog()[item['kind']],item['params'])
assert {p['seed'] for p in result['poses']}=={123,234}
assert all(p['rmsd']>=0 and p['mol'].splitlines()[3][:6]=='  3  2' for p in result['poses'])
assert all(p['symmetryRmsd']>=0 and abs(p['symmetryRmsd']-p['rmsd'])<.002 for p in result['poses'])
assert item['params'].get('flexible',False)==flexible
assert result['engine']['score_method']==scoring
assert item['params'].get('scoring','vina')==scoring
assert scoring+'_score' in (out/'all_modes.csv').read_text().splitlines()[0]
for seed in (123,234):
    args=json.loads((out/f'jobs/R00001_L00001_{seed}/result.json').read_bytes())['inputs']['args']
    assert (args[args.index('--scoring')+1] if '--scoring' in args else 'vina')==scoring
if flexible:
    assert Path(item['params']['flex_file']).name=='target_flex.pdbqt'
    assert result['engine']['flex']==['A:6','A:2']
    assert all(len(p['flex'])==14 and {a['number'] for a in p['flex']}=={2,6} for p in result['poses'])
    assert any(abs(a['x']-1.148)>.01 for p in result['poses'] for a in p['flex']
               if a['number']==6 and a['name']=='CG')
    for seed in (123,234):
        receipt=json.loads((out/f'jobs/R00001_L00001_{seed}/result.json').read_bytes())
        assert '--flex' in receipt['inputs']['args']
        assert receipt['inputs']['flex']==lig.sha((out/'target_flex.pdbqt').read_bytes())
else:
    assert all('flex' not in p for p in result['poses'])
assert (out/'poses.sdf').read_text().count('$$$$')==len(result['poses'])
print('Verified held, paused, resumed and completed CPU',scoring,'search and',len(result['poses']),'mapped poses.')
for bad in [dict(lineage='f'*64),dict(revision=2),dict(pdb=data['pdb']+'REMARK\\n')]:
    try:lig.request(q,dict(data,action='result',job=key,**bad))
    except ValueError:pass
    else:raise AssertionError('Cross-revision result accepted.')
(out/'poses.sdf').write_text('edited')
try:lig.request(q,dict(data,action='result',job=key))
except ValueError:pass
else:raise AssertionError('Tampered poses accepted.')
"""


if __name__=='__main__':
    if sys.argv[1:2] in (['--vina'],['--flex'],['--vinardo'],['--rescore']):
        integration(SOURCE,Path(sys.argv[2]),Path(sys.argv[3]) if len(sys.argv)>3 else SOURCE/'.dockenv',
                    flexible=sys.argv[1]=='--flex',scoring='vinardo' if sys.argv[1]=='--vinardo' else 'vina',
                    rescore=sys.argv[1]=='--rescore')
    else:unittest.main()

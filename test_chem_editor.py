"""Local single-record editor tests. Run in the optional docking environment."""
import base64
import copy
import importlib.util
import json
from pathlib import Path
import sys
import unittest
import xml.etree.ElementTree as ET

if importlib.util.find_spec('rdkit'):
    from rdkit import Chem, rdBase
    if not importlib.util.find_spec('studio_chem_editor'):
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'designer'/'compute-engine'))
    from studio_chem_editor import handle


@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Optional RDKit runtime not installed.')
class ChemEditor(unittest.TestCase):
    def setUp(self):
        self.log = rdBase.BlockLogs()
        self.addCleanup(self.log.__exit__,None,None,None)

    def preview(self,s,**opts):
        return handle(dict(text=s,**opts))

    def test_project_lookup_requires_one_verified_record(self):
        ethanol=self.preview('CCO')
        other=self.preview('CC')
        query=dict(op='lookup',text=ethanol['formats']['inchikey'])
        self.assertEqual(handle(dict(query,records=[other['molblock'],ethanol['molblock']])),{'index':1})
        for records in ([],[other['molblock']],[ethanol['molblock']]*2,['invalid',ethanol['molblock']]):
            with self.assertRaises(ValueError):
                handle(dict(query,records=records))

    def test_round_trip_isotope_map_and_stereopair(self):
        pair = [self.preview('[13CH3:4][C'+tag+'H](F)[NH3+]') for tag in ('@','@@')]
        self.assertNotEqual(pair[0]['identity']['registration'],pair[1]['identity']['registration'])
        self.assertEqual(pair[0]['identity']['ignoreStereo'],pair[1]['identity']['ignoreStereo'])
        for record in pair:
            self.assertEqual(record['details']['charge'],1)
            self.assertIn(record['atoms'][1]['cip'],('R','S'))
            self.assertEqual(record['atoms'][0]['map'],4)
            self.assertEqual(record['atoms'][0]['isotope'],13)
            for fmt in ('v2000','v3000','sdf','cxsmiles','smiles'):
                self.assertEqual(self.preview(record['formats'][fmt])['smiles'],record['smiles'])
            self.assertTrue(any('maps' in note for note in record['losses']['json']))

    def test_loss_warnings_and_unsupported_keys(self):
        original = self.preview('CO')
        reopened = self.preview(original['formats']['inchi'])
        self.assertEqual(reopened['smiles'],'CO')
        self.assertTrue(original['losses']['inchikey'])
        with self.assertRaisesRegex(ValueError,'lookup identifier'):
            self.preview(original['formats']['inchikey'])
        platinum = self.preview('Cl[Pt@SP1](Cl)(N)N')
        self.assertIn('SP',platinum['smiles'])
        self.assertTrue(any('tetrahedral' in s for s in platinum['losses']['v3000']))

    def test_sd_properties_preserved(self):
        m = Chem.MolFromSmiles('[Na+].CC(=O)[O-]')
        m.SetProp('Source','Sample 18')
        m.SetProp('Batch','007')
        sd = Chem.SDWriter.GetText(m)
        r = self.preview(sd,op='standardize',steps=['largest','uncharge'])
        self.assertEqual(r['smiles'],'CC(=O)O')
        self.assertEqual(r['details']['atomMap'],[1,2,3,4])
        self.assertTrue(r['changes'][0].startswith('largest'))
        self.assertTrue(r['changes'][1].startswith('uncharge'))
        self.assertEqual(r['differences'][0]['sourceIndex'],0)
        self.assertIsNone(r['differences'][0]['index'])
        self.assertTrue(any('charge' in d['change'] for d in r['differences']))
        self.assertEqual(r['properties'],{'Source':'Sample 18','Batch':'007'})
        self.assertEqual(self.preview(r['formats']['sdf'])['properties'],r['properties'])
        self.assertEqual(self.preview(sd)['details']['atomMap'],[0,1,2,3,4])
        with self.assertRaisesRegex(ValueError,'single record'):
            self.preview(sd+sd)

    def test_aromatic_and_hydrogen_roundtrips(self):
        r = self.preview('[H]c1ccccc1',op='layout',kekule=True)
        self.assertEqual(len(r['atoms']),7)
        self.assertEqual(len(r['rings'][0]),6)
        self.assertEqual(sum(a['ring'] for a in r['atoms']),6)
        self.assertEqual(sum(a['aromatic'] for a in r['atoms']),6)
        self.assertEqual(sum(b['order']==2 for b in r['bonds']),3)
        self.assertEqual(self.preview(r['molblock'])['smiles'],r['smiles'])
        stripped = self.preview(r['molblock'],op='standardize',steps=['removeHs'])
        self.assertEqual(stripped['details']['atomMap'],list(range(1,7)))

    def test_double_bond_stereo_and_commonchem(self):
        for s in ['F/C=C/Br','F/C=C\\Br']:
            r = self.preview(s)
            self.assertEqual(r['stereo'][0]['specified'],'Specified')
            for k in ['commonchem','json','sdf','v3000']:
                self.assertEqual(self.preview(r['formats'][k])['smiles'],s)
        self.assertIn('commonchem',json.loads(r['formats']['commonchem']))

    def test_enhanced_groups(self):
        a = self.preview('C[C@H](N)C[C@H](O)F |&1:1,4|')
        self.assertEqual(a['stereoGroups'][0]['atoms'],[1,4])
        self.assertNotIn('v2000',a['formats'])
        for k in ['v3000','json','cxsmiles','sdf']:
            self.assertEqual(self.preview(a['formats'][k])['stereoGroups'],a['stereoGroups'])
        self.assertTrue(any('stereo' in item for item in a['losses']['smiles']))

    def test_stereo_limits(self):
        r = self.preview('FC(Br)Cl',op='stereo',limit=1)
        self.assertEqual(len(r['isomers']),1)
        self.assertTrue(any('capped' in item for item in r['warnings']))
        self.assertNotIn('@',r['smiles'])
        self.assertEqual(len(self.preview('FC(Br)Cl',op='stereo',limit=2)['isomers']),2)
        for limit in (0,17,True,3.4):
            with self.assertRaises(ValueError):
                self.preview('FC(Br)Cl',op='stereo',limit=limit)

    def test_graph_from_scratch_and_mapping(self):
        graph = dict(atoms=[dict(symbol='C',x=0,y=0),dict(symbol='O',x=1.5,y=0)],
                     bonds=[dict(begin=0,end=1,order=1)])
        r = self.preview('',op='graph',graph=graph)
        self.assertEqual(r['details']['atomMap'],[None,None])
        self.assertEqual(r['smiles'],'CO')
        for i,a in enumerate(graph['atoms']):
            a['sourceIndex']=i
        graph['atoms'].reverse()
        graph['atoms'].append(dict(symbol='N',x=-1,y=0))
        graph['bonds'].append(dict(begin=1,end=2,order=1))
        graph['atoms'][1].update(isotope=13,map=5)
        original = copy.deepcopy(graph)
        updated = self.preview(r['molblock'],op='graph',graph=graph)
        self.assertEqual(updated['details']['atomMap'],[1,0,None])
        self.assertEqual(updated['atoms'][1]['map'],5)
        self.assertEqual(graph,original)
        self.assertEqual(self.preview(r['molblock'])['smiles'],'CO')
        graph['bonds'].append(dict(begin=2,end=1,order=2))
        with self.assertRaisesRegex(ValueError,'repeat a bond'):
            self.preview(r['molblock'],op='graph',graph=graph)

    def test_unchanged_graph_stereo(self):
        r = self.preview('C[C@H](F)Br')
        graph = {k:r[k] for k in ('atoms','bonds')}
        self.assertEqual(self.preview(r['molblock'],op='graph',graph=graph)['smiles'],r['smiles'])

    def test_metal_bonds(self):
        r = self.preview('N->[Cu+2]<-N')
        self.assertEqual([b['order'] for b in r['bonds']],['dative','dative'])
        self.assertIn('V3000',r['molblock'])
        self.assertEqual(self.preview(r['molblock'])['smiles'],r['smiles'])
        self.assertTrue(any('Coordinate bonds' in s for s in r['losses']['json']))

    def test_review_proposals(self):
        r = self.preview('CCO',op='bonds',reference='C=CO')
        self.assertTrue(r['reviewRequired'])
        self.assertEqual(r['smiles'],'C=CO')
        self.assertTrue(any('Bond' in d['change'] for d in r['differences']))
        with self.assertRaisesRegex(ValueError,'explicit 3D'):
            self.preview('CCO',op='bonds')
        water = self.preview('[H]O[H]',op='embed')
        inferred = self.preview(water['molblock'],op='bonds',charge=0)
        self.assertTrue(inferred['reviewRequired'])
        self.assertEqual(inferred['smiles'],'[H]O[H]')

    def test_3d_retention_and_graph_invalidation(self):
        r = self.preview('CCCO',op='embed')
        self.assertTrue(r['is3D'])
        self.assertEqual(r['details']['atomMap'],[0,1,2,3])
        self.assertEqual(self.preview('CCCO',op='embed')['molblock'],r['molblock'])
        layout = self.preview(r['molblock'],op='layout')
        self.assertTrue(layout['is3D'])
        self.assertEqual(layout['molblock'],r['molblock'])
        graph = {k:r[k] for k in ('atoms','bonds')}
        copy2d = self.preview(r['molblock'],op='graph',graph=graph)
        self.assertFalse(copy2d['is3D'])
        self.assertTrue(any('2D copy' in note for note in copy2d['warnings']))

    def test_aligned_core_and_drawings(self):
        r = self.preview('Cc1ccccc1',op='compare',reference='c1ccccc1',indices=True)
        self.assertEqual(len(r['alignment']),6)
        self.assertEqual(r['highlight'],[0])
        self.assertTrue(ET.fromstring(r['formats']['sheet']).tag.endswith('svg'))
        self.assertIn('canonical',r['referenceIdentity'])
        self.assertNotIn('registration',r['matches'])
        self.assertTrue(ET.fromstring(r['svg']).tag.endswith('svg'))
        self.assertNotIn('rdkit:mol',r['svg'])
        if 'png' in r['formats']:
            png = base64.b64decode(r['formats']['png'])
            self.assertTrue(png.startswith(b'\x89PNG'))
            self.assertFalse(Chem.MetadataFromPNGString(png))
        self.assertEqual(self.preview('CCCO',path=[0,3])['path'],[0,1,2,3])

    def test_rejection_messages(self):
        with self.assertRaisesRegex(ValueError,'atom 2'):
            self.preview('CC(C)(C)(C)C')
        for source in ('','invalid!','C C','CC\nC','C'*513,'{"molecules":[]}'):
            with self.subTest(source=source[:20]),self.assertRaises(ValueError):
                self.preview(source)
        with self.assertRaisesRegex(ValueError,'Unknown preparation step'):
            self.preview('CCO',op='standardize',steps=['untrusted command'])


if __name__=='__main__':
    unittest.main()

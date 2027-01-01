"""Small synthetic checks. No external downloads, queue writes or receptor needed."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import studio_ligand_states as service
from studio_microstates import enumerate_states

OPTIONS=dict(seed=149,states=5,conformers=3)
EXAMPLE=Path(__file__).with_name('ethanol-test.sdf')


class StateInputs(unittest.TestCase):
    def test_one_reviewed_record(self):
        block=service._source(EXAMPLE.read_text(encoding='ascii'))
        self.assertTrue(block.endswith('M  END\n'))
        padded=block.replace('M  END','M  END  ')
        self.assertEqual(service._source(padded),padded)
        rows=block.splitlines()
        rows[2]='Peptide Studio (approximate PDB graph)'
        for invalid in [block+'$$$$\n'+block,block+'$$$$\nother','\n'.join(rows),block.replace('V2000','V3000')]:
            with self.assertRaises(ValueError):
                service._source(invalid)

    def test_options_and_frozen_file(self):
        block=service._source(EXAMPLE.read_text(encoding='ascii'))
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'state-inputs'/(service.digest(block.encode())+'.mol')
            path.parent.mkdir()
            path.write_bytes(block.encode())
            params=dict(OPTIONS,ligand_file=str(path))
            service.validate(service.KIND,params)
            for fields in [dict(seed=True),dict(seed=2**31),dict(conformers=6),dict(states=0),dict(name='notes')]:
                with self.assertRaises(ValueError):
                    service.validate(service.KIND,{**params,**fields})
            path.write_bytes(('Edited '+block).encode())
            with self.assertRaises(ValueError):
                service.validate(service.KIND,params)


@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Use the docking environment to test RDKit.')
class StatePreparation(unittest.TestCase):
    def test_chemistry_and_stereo(self):
        from rdkit import Chem
        parent=Chem.MolFromSmiles('N[C@@H](C)C(=O)O')
        original=Chem.FindMolChiralCenters(parent)
        rows=enumerate_states(parent,limit=8,conformers=1)
        self.assertTrue({-1,0,1}.issubset({r['charge'] for r in rows}))
        self.assertTrue(any(r['charge']==0 and r['kind']=='protonation' for r in rows))
        for row in rows:
            mol=Chem.MolFromMolBlock(row['mol'])
            self.assertEqual(Chem.GetFormalCharge(mol),row['charge'])
            self.assertEqual(Chem.FindMolChiralCenters(mol),original)
            self.assertTrue(mol.GetConformer().Is3D())

    def test_reproducible_shapes_and_provenance(self):
        from rdkit import Chem
        parent=Chem.MolFromSmiles('CN1CCN(CC1)C')
        block=Chem.MolToMolBlock(parent)
        report=service.prepare(block,OPTIONS)
        self.assertEqual(report,service.prepare(block,OPTIONS))
        rows=report['rows']
        self.assertEqual({r['charge'] for r in rows},{0,1})
        self.assertTrue(any(r['ringRms']>=.2 for r in rows))
        for row in rows:
            meta=json.loads(row['mol'].splitlines()[2][len(service.PREFIX):])
            self.assertEqual(meta['sourceSha256'],service.digest(block.encode()))
            self.assertLessEqual(meta['delta'],8)
            data=dict(ligand=row['mol'],preparation=meta,reference=False)
            service.validate_preparation(data)
            if row['charge']:
                altered='\n'.join(l for l in row['mol'].splitlines() if not l.startswith('M  CHG'))
                with self.assertRaises(ValueError):
                    service.validate_preparation(dict(data,ligand=altered))
            for changed in [dict(reference=True),dict(preparation=dict(meta,charge=9)),dict(preparation=None)]:
                with self.assertRaises(ValueError):
                    service.validate_preparation({**data,**changed})

    def test_mapping_skips_explicit_hydrogens_and_retains_atom_order(self):
        from rdkit import Chem
        parent=Chem.AddHs(Chem.MolFromSmiles('CCO'))
        permuted=Chem.RenumberAtoms(parent,[3,0,1,4,2,5,6,7,8])
        rows=enumerate_states(permuted,limit=1,conformers=1)
        self.assertEqual(rows[0]['atomMap'],[2,3,5])
        self.assertEqual(rows[0]['kind'],'input')

    def test_tautomer_and_unsupported_inputs(self):
        from rdkit import Chem
        rows=enumerate_states(Chem.MolFromSmiles('O=c1cccc[nH]1'),conformers=1)
        self.assertIn('tautomer',{r['kind'] for r in rows})
        for smi in ['CC.CC','[Na+]','C[CH2]','CC[SiH3]']:
            with self.assertRaises(ValueError):
                enumerate_states(Chem.MolFromSmiles(smi))


if __name__=='__main__':
    unittest.main()

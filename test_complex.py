"""Offline all-chain checks. Pass --openmm to include an isolated CPU preparation."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import studio_topology as top
from test_topology import gly, pdb, site, atom_map


def dimer():
    """Two synthetic Ala-Ala chains with a small interface and reused residue IDs."""
    backbone=[
        (1,'N',-1.458,0.,0.),(1,'CA',0.,0.,0.),(1,'C',.551,1.422,0.),
        (1,'O',1.452,1.749,.773),(1,'CB',.502,-.793,-1.212),
        (2,'N',.005,2.263,-.872),(2,'CA',.441,3.650,-.974),
        (2,'C',.310,4.370,.364),(2,'O',1.231,5.059,.802),
        (2,'CB',-.372,4.353,-2.067),(2,'OXT',-.772,4.215,.970)]
    lines=[]
    entries=[]
    for chain,dx in [('A',0),('B',5.5)]:
        for n,name,x,y,z in backbone:
            serial=len(entries)+1
            element=name[0]
            lines.append(f'ATOM  {serial:5} {(" "+name):4} ALA {chain}{n:4}    '
                         f'{x+dx:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}  ')
            entries.append(dict(serial=serial,position=[x+dx,y,z],
                                key=json.dumps([chain,n,'',False,0,name,element,'',0],separators=(',',':'))))
        lines.append('TER')
    return '\n'.join(lines+['END','']), entries


def with_ions():
    raw,entries=dimer()
    records=[]
    for n,(name,charge,x) in enumerate([('NA','1+',-4.),('CL','1-',8.)],1):
        serial=len(entries)+1
        records.append(f'HETATM{serial:5} {name:4} {name:>3} I{n:4}    '
                       f'{x:8.3f}{1.:8.3f}{4.:8.3f}  1.00  0.00          {name:>2}{charge}')
        key=json.dumps(['I',n,'',True,0,name,name,'',0],separators=(',',':'))
        entries.append(dict(serial=serial,position=[x,1.,4.],key=key))
    return raw.replace('END\n','\n'.join(records)+'\nEND\n'),entries


def prepare(root,ions=False):
    """Optional real OpenMM integration check. Never touches the live queue."""
    import studio_dynamics as md
    raw,entries=with_ions() if ions else dimer()
    source=root/'dimer.pdb'
    source.write_bytes(raw.encode())
    out=root/'preparation'
    md.run(md.PREP,dict(chain='*',peptide=str(source),platform='CPU',threads=1,
                        iterations=100,salt=0,padding=1.,box='cube'),out)
    digest=top.sha(source.read_bytes())
    result=top.review(out,dict(settings=dict(chain='*'),atoms=entries),digest,'test')
    info=result['topology']
    print(info['summary'])
    count=len(entries)-(2 if ions else 0)
    assert info['ok'] and info['chains']==['A','B'] and info['matched']==count
    assert info['interface']['input_contacts']>0 and info['interface']['retained']>0
    assert info['missing']==info['excluded']==0
    assert len({j for i,j,k in result['mapping'] if k=='matched'})==count
    if ions:
        assert info['retainedIons']==2
        assert [item['charge_e'] for item in info['interface']['ions']]==[1.,-1.]
        assert [i for i,j,k in result['mapping'] if k=='retained-ion']==[22,23]
    return result


class ComplexTests(unittest.TestCase):
    def test_require_explicit_monatomic_identity_charge_and_no_links(self):
        raw,entries=with_ions()
        top.validate_complex(raw)
        top.match_map(list(top.atoms(raw)),entries)
        self.assertEqual([x['name'] for x in top.input_ions(list(top.atoms(raw)))],['NA','CL'])
        for bad in [raw.replace('NA1+','NA  '),raw.replace('CL1-','CL1+'),raw.replace('NA1+','CA1+'),
                    raw.replace('CL I   2','CL I   1'),raw.replace('END','CONECT   23   24\nEND'),
                    raw.replace('  1.00  0.00          NA','  0.50  0.00          NA')]:
            with self.assertRaises(ValueError):
                top.validate_complex(bad)

    def test_assembly_and_interface(self):
        raw,entries=dimer()
        result,mapping=top.compare(raw,entries,raw,'*')
        self.assertTrue(result['ok'],result['issues'])
        self.assertEqual(result['chains'],['A','B'])
        self.assertEqual(mapping,[[i,i,'matched'] for i in range(22)])
        xyz=[tuple(x/10 for x in e['position']) for e in entries]
        audit=top.complex_audit(raw,raw,xyz)
        self.assertEqual(audit['retained'],2)
        self.assertEqual(audit['lost'],0)
        shifted=[(x+1 if i>=11 else x,y,z) for i,(x,y,z) in enumerate(xyz)]
        self.assertEqual(top.complex_audit(raw,raw,shifted)['lost'],2)

    def test_dropped_chain_reordered_chains_and_relative_displacement(self):
        raw,entries=dimer()
        a,b=raw.split('TER\n')[:2]
        for bad in [a+'END\n',b+'TER\n'+a+'TER\nEND\n',raw.replace(' 5.500',' 6.000')]:
            self.assertFalse(top.compare(raw,entries,bad,'*')[0]['ok'])
        for bad in [raw.replace('ALA B','ALA A'),raw.replace('ALA B','ALA  '),
                    raw.replace('ALA A','MSE A'),raw.replace('1.00  0.00','0.00  0.00')]:
            with self.assertRaises(ValueError):
                top.validate_complex(bad)

    def test_terminal_oxygens_and_only_water_excluded(self):
        pair=gly(1)+gly(6,4.,chain='B')
        water=site(20,'O',7.,res='HOH',hetero=True)
        protein=pair[:4]+[site(5,'OXT',2.7)]+pair[4:]+[site(10,'OXT',6.7,chain='B')]
        info,rows=top.compare(pdb(pair+[water]),atom_map(pair+[water]),pdb(protein),'*')
        self.assertTrue(info['ok'],info['issues'])
        self.assertEqual((info['added'],info['excluded']),(2,1))
        self.assertEqual(rows[8],[8,None,'excluded'])
        for name in ('ZN','MSE','HEM'):
            with self.assertRaisesRegex(ValueError,'heterogens'):
                top.validate_complex(pdb(pair+[site(20,'O',7.,res=name,hetero=True)]))

    def test_intra_assembly_disulfide_must_map_exactly(self):
        sites=gly(1,res='CYS')+[site(5,'SG',1.5,res='CYS',element='S')]
        sites+=gly(6,4.,chain='B',res='CYS')+[site(10,'SG',3.5,chain='B',res='CYS',element='S')]
        header='SSBOND   1 CYS A    7    CYS B    7                          1555   1555\n'
        before=header+pdb(sites)
        after=pdb(sites).replace('END\n','CONECT    5   10\nCONECT   10    5\nEND\n')
        info,_=top.compare(before,atom_map(sites),after,'*')
        self.assertTrue(info['ok'],info['issues'])
        self.assertEqual(info['disulfides'],1)
        for a,b in [(before,pdb(sites)),(pdb(sites),after),(before,after.replace('    5','    4'))]:
            self.assertFalse(top.compare(a,atom_map(sites),b,'*')[0]['ok'])

    def test_old_single_chain_mode_still_removes_other_chains(self):
        raw,entries=dimer()
        protein=raw.split('TER\n')[0]+'TER\nEND\n'
        info,_=top.compare(raw,entries,protein,'A')
        self.assertTrue(info['ok'])
        self.assertEqual(info['excluded'],11)


if __name__=='__main__':
    if sys.argv[1:] in (['--openmm'],['--ions']):
        with tempfile.TemporaryDirectory() as tmp:
            prepare(Path(tmp),sys.argv[1]=='--ions')
    else:
        unittest.main()

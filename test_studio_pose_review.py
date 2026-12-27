"""Tests for the Scheduler's severe ligand–protein contact flag."""
import math
import random
import unittest
from studio_ligand import clash_counter


def pdb_atom(i,name,pos,element='C'):
    x,y,z=pos
    return f'ATOM  {i:5d} {name:>4s} LYS A   7    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n'


def ligand(points,element='C'):
    header=f'Model\nTest\n\n{len(points):3d}  0  0  0  0  0  0  0  0  0  0 V2000\n'
    return header+''.join(f'{x:10.4f}{y:10.4f}{z:10.4f} {element:<3s}\n' for x,y,z in points)+'M  END\n'


class ContactTests(unittest.TestCase):
    def test_strict_boundary_and_exclusions(self):
        source=pdb_atom(1,'CA',(-1.1,0,0))+pdb_atom(2,'H',(0,0,0),'H')
        source+=pdb_atom(3,'O',(0,0,0),'O').replace('ATOM  ','HETATM')
        count=clash_counter(source)
        self.assertEqual(count(ligand([(.9,0,0)])),0)
        self.assertEqual(count(ligand([(.8999,0,0)])),1)
        self.assertEqual(count(ligand([(.8999,0,0)],'D')),0)

    def test_pose_specific_replacement(self):
        source=pdb_atom(1,'CA',(0,0,0))+pdb_atom(2,'CB',(1,0,0))+pdb_atom(3,'CG',(2,0,0))
        count=clash_counter(source,['A:7'])
        moving=[dict(chain='A',number=7,name=n,x=x,y=0,z=0) for n,x in [('CB',1),('CG',5)]]
        self.assertEqual(count(ligand([(0,0,0)]),moving),2)
        self.assertEqual(count(ligand([(3,0,0)]),moving),0)
        self.assertEqual(count(ligand([(5,0,0)]),moving),1)
        self.assertEqual(clash_counter(source)(ligand([(3,0,0)])),1)
        for incomplete in ([],moving[:1],moving+moving):
            with self.assertRaises(ValueError):
                count(ligand([(3,0,0)]),incomplete)

    def test_against_exhaustive(self):
        rng=random.Random(357)
        def cloud(n):
            return [tuple(rng.randrange(-7000,7000)/1000 for _ in range(3)) for i in range(n)]
        protein=cloud(190)
        count=clash_counter(''.join(pdb_atom(i,'CA',xyz) for i,xyz in enumerate(protein,1)))
        for _ in range(6):
            poses=cloud(40)
            self.assertEqual(count(ligand(poses)),sum(math.dist(a,b)<2 for a in poses for b in protein))


if __name__=='__main__':
    unittest.main()

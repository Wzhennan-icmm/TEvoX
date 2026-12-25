"""Coordinate and nuisance controls for disjoint host placement."""
from collections import defaultdict
from fractions import Fraction
import unittest

from host_score import WIDTH,unique,anchor,joint,project
from host_phase import marker_set,contrast


class TestHost(unittest.TestCase):
    def test_competing(self):
        a=('chr','+',{},60)
        b=('alt','-',{},0)
        self.assertIsNone(unique([a,b]))
        self.assertIsNone(unique([b]))
        self.assertEqual(unique([a]),a)

    def test_reverse_coordinates(self):
        r=dict(strand='-',qstart='0',qend='5',tstart='60',tend='65',cigar='5=')
        m=project(r)
        self.assertEqual(m[0],(-65,True))
        self.assertEqual(m[4],(-61,True))
        maps={('tag','siteLW'):[('chr','-',m,60)]}
        self.assertEqual(anchor(maps,'tag','site','L','W','chr','-',-60)[-1],0)

    def test_distal_location(self):
        maps={('asm','kLC'):[('chr','+',{n:(1000+n,True) for n in range(5000)},60)]}
        self.assertEqual(anchor(maps,'asm','k','L','C','chr','+',9000)[-1],1)
        self.assertEqual(anchor(maps,'asm','k','L','C','chr','+',9801)[-1],0)
        self.assertEqual(anchor(maps,'asm','k','L','C','chr','-',9000)[-1],0)

    def test_short_exact(self):
        maps=defaultdict(list)
        d={i:(i+30,True) for i in range(WIDTH-50,WIDTH+50)}
        maps['asm','kJ']=[('chr','+',d,60)]
        self.assertEqual(joint(maps,'asm','k',200)[2:6],(WIDTH+30,WIDTH+30,'SHORT',1))
        d[WIDTH]=(WIDTH+30,False)
        self.assertEqual(joint(maps,'asm','k',200)[5],0)
        del d[WIDTH+6]
        self.assertIsNone(joint(maps,'asm','k',200))

    def test_markers(self):
        m={i:(i,i not in (WIDTH-40,WIDTH-20,WIDTH+60,WIDTH+80)) for i in range(WIDTH-100,WIDTH+100)}
        del m[WIDTH+59]
        keep=marker_set(m,{'L':3000,'R':3200})
        self.assertEqual([(t,p) for t,p,x in keep if x],[('L',2960),('R',3280)])

    def test_exact_permutation(self):
        x=[('LONG',Fraction(0)),('LONG',Fraction(1)),('OPPOSING_LENGTH',Fraction(1))]
        self.assertEqual(contrast(x),[2,1,.5,1.,2,3])
        with self.assertRaises(ValueError):contrast(x[:-1])


if __name__=='__main__':
    unittest.main()

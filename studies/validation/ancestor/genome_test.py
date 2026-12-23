"""Audit both coordinate orientations, inserted bases and ambiguous anchors."""
import unittest
from genome import projection
from genome_context import bracket


class AlignmentCheck(unittest.TestCase):
    def setUp(self):
        self.point = dict(start=1500,end=1600,strand='+')
        self.paf = dict(qstart=0,qend=4000,length=4000,tstart=200,tend=4200,target='t',
                        strand='+',mapq=60,primary='1',cigar='4000=')

    def test_orientation(self):
        self.assertEqual(projection(self.point,self.paf)[:4], ('t','+',1700,1800))
        self.assertEqual(projection(self.point,dict(self.paf,strand='-'))[:4],('t','-',2600,2700))

    def test_cut_projection_on_indels(self):
        empty = dict(self.paf,cigar='1500=100I2400=',tend=4100)
        self.assertEqual(projection(self.point,empty)[2:4],(1700,1700))
        full = dict(self.paf,cigar='1500=100D2500=',tend=4300)
        self.assertEqual(projection(dict(self.point,end=1500),full)[2:4],(1700,1800))

    def test_low_quality(self):
        self.assertEqual(projection(self.point,dict(self.paf,mapq=255))[-2:],(0,0))
        with self.assertRaises(ValueError):
            projection(self.point,dict(self.paf,cigar='4000M'))

    def test_brackets(self):
        left=dict(q0=0,q1=1000,t0=3000,t1=4000,target='t',strand='-',line=2)
        right=dict(q0=2000,q1=3000,t0=1000,t1=2000,target='t',strand='-',line=3)
        self.assertEqual(bracket(self.point,[left,right])[1],(2,3,'t','-',2000,3000,2400,2500))
        self.assertEqual(bracket(self.point,[left,right,left])[0],'AMBIGUOUS')
        self.assertEqual(bracket(self.point,[left,dict(right,strand='+')])[0],'REARRANGED')
        self.assertEqual(bracket(self.point,[left])[0],'MISSING')


if __name__=='__main__':
    unittest.main()

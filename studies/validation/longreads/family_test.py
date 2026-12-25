"""Tests for orientation-aware grouping and terminal-preserving controls."""
import random
import unittest
from collections import Counter
from family_controls import shuffle
from family_group import decode,collect
from family_scan import consensus,geometry
from family_profile import mode


def hsp(i,q,x,n,strand='+'):
    return decode(dict(assembly='test',contig='ctg',id=i,qstart=q,qend=q+n,
                       start=x,end=x+n,strand=strand,columns=n,matches=n,geometry=str(n)+'=',
                       evalue=1e-10,score=n))


class FamilyTests(unittest.TestCase):
    def test_geometry(self):
        self.assertEqual(geometry('53AG0T-20-A0-C20'),'53=1X1I20=2D20=')
        with self.assertRaises(ValueError):
            decode(dict(hsp(1,0,0,212),geometry='210=2X'))

    def test_overlap(self):
        self.assertFalse(collect([hsp(1,106,0,106),hsp(2,0,45,61,'-')])[0])
        self.assertFalse(collect([hsp(1,106,0,106),hsp(2,0,45,61)])[0])
        self.assertFalse(collect([hsp(1,0,10,102),hsp(2,120,500,92)])[0])

    def test_paired(self):
        for strand,x,y in [('+',100,222),('-',222,100)]:
            accepted=collect([hsp(1,0,x,102,strand),hsp(2,120,y,92,strand)])[0]
            self.assertEqual(len(accepted),1)
            self.assertEqual(accepted[0]['state'],'PAIR')
            self.assertEqual(accepted[0]['start'],100)
        x=hsp(1,0,0,212)
        y=hsp(2,0,0,212,'-')
        self.assertEqual(len(collect([x,y])[0]),1)

    def test_shuffled(self):
        a='ABBCDBAADABACADDBBCADBA'
        b=shuffle(random.Random(1),a)
        self.assertNotEqual(a,b)
        self.assertEqual(Counter(zip(a,a[1:])),Counter(zip(b,b[1:])))

    def test_profiles(self):
        aligned,core=consensus(dict(A='ABCD',B='ABCD',C='ACD'))
        self.assertEqual(aligned['C'],'A-CD')
        self.assertEqual(core,'ABCD')
        self.assertEqual(mode(['0-','0-','10','00']),'0?')
        with self.assertRaises(ValueError):mode(['1','2'])


if __name__=='__main__':
    unittest.main()

"""Geometry, orientation and copy names cannot substitute for aligned cores."""
from types import SimpleNamespace
import unittest
from candidate import registered, paired, signed
from period import period
from polarity import resolve


class Shared(unittest.TestCase):
    def test_direction(self):
        a = {'family':'F','strand':'-'}
        self.assertEqual(signed(SimpleNamespace(strand='-'),a),'F+')
        self.assertFalse(paired({'F+':{'yakuba'},'F-':{'erecta'}}))
        self.assertEqual(paired({'F+':{'yakuba','erecta'}}),{'F+'})

    def test_overlap(self):
        def hit(a,b=100,ref='shared',strand='+'):
            return SimpleNamespace(ref=ref,rs=a,re=a+b,strand=strand)
        self.assertTrue(registered(hit(0),hit(30)))
        for h in (hit(31),hit(0,40),hit(0,ref='alias'),hit(0,strand='-')):
            self.assertFalse(registered(hit(0),h))

    def test_all_four_probes(self):
        rows = [dict(source=g,run=m,native=m,contig='c',strand='+',mapq=60,primary=1,
                     state='J',start=200,end=200,masked=0)
                for g in ('yakuba','erecta') for m in ('F','J')]
        self.assertEqual(resolve(rows)[0],'J')
        for weakened in [rows[1:],rows+[dict(rows[0],primary=0,contig='d')],
                         [dict(rows[0],state='F')]+rows[1:],
                         [dict(rows[0],masked=1)]+rows[1:],
                         [dict(rows[0],mapq=255)]+rows[1:]]:
            self.assertNotIn(resolve(weakened)[0],('J','F'))

    def test_period(self):
        self.assertEqual(period('ATTGCC'*5),(1.,-6))
        self.assertEqual(period('N'*18)[0],0)
        self.assertLess(period('AGTTCATGACCTAATGGCGTCCA')[0],.65)


if __name__=='__main__':
    unittest.main()

"""Synthetic checks. Run with python3 -B studies/validation/breakpoint/relative_test.py."""
from collections import Counter
import random
import unittest

from relative import chain, maps, project, rc, shuffles, tir_scan


class RelativeTests(unittest.TestCase):
    def setUp(self):
        self.l = 'q 2600 0 1200 + c 10000 3000 4200 1200 1200 60 tp:A:P cg:Z:1200='.split()
        self.r = 'q 2600 1400 2600 + c 10000 4700 5900 1200 1200 60 tp:A:P cg:Z:1200='.split()

    def test_split_projection(self):
        self.assertEqual(project([self.l,self.r],2600,1200)[:4],('c','+',4200,4700))
        self.l[2:5],self.r[2:5]=['1400','2600','-'],['0','1200','-']
        self.assertEqual(project([self.l,self.r],2600,1200)[:4],('c','-',4200,4700))

    def test_incompatible_or_competing_arms(self):
        for rows in ([self.l], [self.l,self.r,self.l]):
            with self.assertRaises(ValueError):
                project(rows,2600,1200)
        for k,v in [(5,'other'),(11,'39'),(11,'255'),(12,'tp:A:S')]:
            r=self.r.copy()
            r[k]=v
            with self.assertRaises(ValueError):
                project([self.l,r],2600,1200)

    def test_collinearity(self):
        def hit(a,c,bits):
            return dict(a=a,b=a+10,c=c,e=c+10,bits=bits)
        first,last=hit(0,0,40),hit(20,20,50)
        self.assertEqual(chain([hit(0,22,80),last,first,hit(7,12,70)]),(90,(first,last)))
        with self.assertRaises(ValueError):
            maps([{**first,'pairs':'1,0,1;2,0,3'}])

    def test_decoys(self):
        s='TTACACAGATGTTGCACTACCTGC'
        draws=shuffles(s,random.Random(12))
        def pairs(t):
            return Counter(zip(t,t[1:]))
        for _ in range(10):
            d=next(draws)
            self.assertEqual((s[0],s[-1],pairs(s)),(d[0],d[-1],pairs(d)))

    def test_tir(self):
        left='AGCCTACCCATTTGCCTCAGTTCATTG'
        seq='C'*40+'TA'+left+'C'*100+rc(left)+'TA'+'C'*40
        calls=tir_scan(seq,53,len(seq)-57,len(left),left)
        self.assertEqual(calls[1:5],(27,1,-11,15))
        self.assertEqual(tir_scan('C'*300,80,220,27,left)[:3],(0,-1,0))


if __name__=='__main__':
    unittest.main()

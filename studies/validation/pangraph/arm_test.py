"""Tests for independent return of each end and the repeat-retention check."""
import random
import unittest
from arm_extend import extend
from return_pair import corroborate
from testsites_score import project


class ReturnTest(unittest.TestCase):
    def test_free_ends(self):
        rng=random.Random(783)
        q=''.join(rng.choices('ACGT',k=90))
        s='TTTTT'+q+'C'*42
        t=extend(q,s)
        self.assertEqual(t[:3],(95,1,180))
        self.assertEqual(t[-4:],(90,90,48,12))
        self.assertEqual(extend(q[::-1],s[::-1])[0],132)
        self.assertEqual(extend(q,q+'TT'+q)[1],2)
        self.assertEqual(extend(q,q+'TT'+q)[3],0)

    def test_score_consistency(self):
        rng=random.Random(303)
        for _ in range(8):
            a,b=(''.join(rng.choices('ACGT',k=n)) for n in (26,66))
            ans=extend(a,b)
            def prefix(q,t):
                scores=list(range(0,-4*(len(q)+1),-4))
                for c in t:
                    other=[0]
                    for i,x in enumerate(q):
                        other.append(max(scores[i]+(2 if c==x else -3),
                                         scores[i+1]-4,other[-1]-4))
                    scores=other
                return scores[-1]
            v=[prefix(a,b[:i]) for i in range(len(b)+1)]
            self.assertEqual(ans[:3],(v.index(max(v)),v.count(max(v)),max(v)))

    def test_reverse(self):
        d=project(dict(strand='-',qend=20,qstart=0,tstart=30,tend=50,cigar='20='))
        self.assertEqual(d[9][0],-41)
        self.assertEqual(d[10][0],-40)

    def test_conservative(self):
        hit=dict(contig='A',endpoint_ties=1,margin=12,matches=450,columns=600,last48=30,last12=12)
        self.assertTrue(corroborate(hit,8,'A'))
        self.assertFalse(corroborate(hit,-9,'A'))
        self.assertFalse(corroborate(hit,0,'B'))
        for field in ('margin','matches','last48','last12'):
            self.assertFalse(corroborate({**hit,field:hit[field]-1},0,'A'))
        self.assertFalse(corroborate({**hit,'endpoint_ties':2},0,'A'))


if __name__=='__main__':
    unittest.main()

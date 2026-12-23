"""Small deterministic checks of off-locus controls and breakpoint calculations."""
import random
import unittest
from collections import Counter

from context import shuffled, summarize, junction, duplication, revcomp, tandem


class ContextTest(unittest.TestCase):
    def test_dinucleotide_preserved(self):
        seq = 'TTGACTAGTACGGGACTAATTTAGCCATTAG'
        rng = random.Random(17)
        for _ in range(25):
            s = shuffled(seq, rng)
            self.assertEqual((s[0],s[-1]),(seq[0],seq[-1]))
            self.assertEqual(Counter(zip(s,s[1:])),Counter(zip(seq,seq[1:])))

    def test_collapsed_hits(self):
        hsps = [('a',20,60,0,45,50,1e-7), ('a',100,140,10,70,55,1e-5),
                ('a',120,160,0,65,45,1e-6), ('a',1200,1250,20,100,42,.2),
                ('b',100,140,55,100,30,.6)]
        depth = Counter()
        self.assertEqual(summarize(hsps,100,depth),(55,80,3,3,1))
        self.assertEqual(depth[15],1)
        self.assertEqual(depth[65],3)
        self.assertEqual(summarize([],100),(0,0,0,0,0))

    def test_tsd_and_inverted_repeat(self):
        target = 'ACCT'
        end = 'GCATGGAT'
        element = end+'C'*80+revcomp(end)
        seq = 'A'*100+target+element+target+'T'*100
        for shift in range(5):
            a, b = 100+shift,104+len(element)+shift
            left, right, _, joint = junction(seq,a,b)
            self.assertEqual((left,right),(shift,4-shift))
            self.assertGreaterEqual(joint,len(end))

    def test_tandem(self):
        self.assertEqual(tandem('GACGTACGTACGTT'),12)
        self.assertEqual(tandem('TCCCCCAC'),5)
        self.assertEqual(tandem('AGCT'),0)

    def test_local_copy(self):
        body = 'ACGGTACG' * 10
        seq = 'T'*1000+body+'G'*1000
        self.assertEqual(duplication(seq,1000,1080),2)
        for source in (body, revcomp(body)):
            seq = 'A'*920+source+body+'G'*1000
            self.assertEqual(duplication(seq,1000,1080),80)


if __name__ == '__main__':
    unittest.main()

import itertools
from collections import Counter
from math import factorial
import unittest
from interruptions import phase_distribution, measure, evaluate, unanimous


class Exact(unittest.TestCase):
    def test_inversion_against_enumeration(self):
        for ref,carrier in [('AABCDEF','ABBBDD.'),('AABBCC','ABBCDD'),('ABC','...'),('AAA','ABA')]:
            labels = sorted(set(ref)-{'D','E','F'})
            pairs = [(ref.count(x),carrier.count(x)) for x in labels]
            dist = phase_distribution(len(ref),pairs)
            expected = Counter(sum(x==y and x in labels for x,y in zip(ref,p))
                               for p in itertools.permutations(carrier))
            self.assertEqual(sum(dist),factorial(len(ref)))
            self.assertEqual(dist,[expected[i] for i in range(max(expected)+1)])

    def test_residuals(self):
        ref = 'CG'+'AT'*9
        hit = measure(ref,ref,2)
        self.assertEqual(hit[1],2)
        self.assertEqual(evaluate(len(ref),*hit),('0.01',1))
        self.assertEqual(measure(ref,'AT'*10,2)[1],0)
        self.assertEqual(measure('ACGT','ACGT',2)[1],0)
        self.assertEqual(unanimous({'a':'T','b':'N'}),'.')
        self.assertEqual(unanimous({'a':'T','b':'T','c':'C'}),'.')
        self.assertEqual(unanimous({'a':'T','b':'T'}),'T')
        self.assertEqual(evaluate(18,0,0,'.'),('.',0))

    def test_malformed(self):
        for case in [(22,2,2,'22'),(10,1,2,'10,1,3'),(10,1,2,'10,5,5'),(10,0,1,'.')]:
            with self.assertRaises(ValueError):
                evaluate(*case)


if __name__=='__main__':
    unittest.main()

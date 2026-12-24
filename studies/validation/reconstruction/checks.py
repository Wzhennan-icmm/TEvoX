"""Small guards for splice boundaries, conservative group pooling and unknowns."""
import unittest

from compare import classify
from splice import review,rc


class Boundaries(unittest.TestCase):
    def test_same_species_once(self):
        groups=dict(A='1',B='1',C='2')
        self.assertEqual(classify({'A':'J','B':'J'},groups)[2],'ONE_GROUP')
        self.assertEqual(classify({'A':'J','C':'J'},groups)[2],'MULTI_JOIN')
        self.assertEqual(classify({'A':'J','B':'F','C':'J'},groups)[2],'CONFLICT')
        self.assertEqual(classify({},groups)[2],'UNRESOLVED')

    def test_splice(self):
        r=dict(start=100,end=155,left=103,right=158,donor='GT',acceptor='AG',feature='INTRON')
        self.assertTrue(review(r))
        self.assertFalse(review(dict(r,donor='TG')))
        self.assertFalse(review(dict(r,right=161)))
        self.assertEqual(rc(b'CTGTTAC'),b'GTAACAG')

    def test_short_site(self):
        r=dict(start=100,end=100,left=15,right=180,feature='EXON')
        self.assertTrue(review(r))
        self.assertFalse(review(dict(r,left=80)))
        self.assertFalse(review(dict(r,end=135)))


if __name__=='__main__':
    unittest.main()

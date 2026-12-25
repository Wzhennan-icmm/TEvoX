"""Coordinate and edit-distance controls for the exploratory tract comparison."""
import random
import unittest
from extra_compare import edits
from extra_live import fragment
from pao_ltr import distance


class ExtraTest(unittest.TestCase):
    def test_distance(self):
        rng=random.Random(1800)
        for _ in range(80):
            a,b=[''.join(rng.choices('01',k=rng.randrange(1,65))) for i in range(2)]
            self.assertEqual(edits(a,b),distance(a,b))

    def test_strand(self):
        row=dict(tstart='2949055',strand='+',qstart='7',length='1040',qend='1007',
                 cigar='100=800I100=')
        self.assertEqual(fragment(row),(107,907,2949155))
        self.assertEqual(fragment(dict(row,strand='-')),(133,933,2949155))
        with self.assertRaises(ValueError):fragment(dict(row,cigar='100=200I700='))


if __name__=='__main__':
    unittest.main()

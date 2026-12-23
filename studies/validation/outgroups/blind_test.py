"""Offline checks for the held-out outgroup truth and scoring conventions."""
from collections import Counter
import random
import unittest

from blind_generate import CALLABLE, NEGATIVE, SEEDS, design
from blind_score import compare, evaluate


class HeldOutTests(unittest.TestCase):
    def setUp(self):
        self.truth = dict(contig='q', strand='-', start='1200', end='1222', state='F', valid='1',
                          case='ordinary', rate='24', bin='16-29')
        self.call = dict(self.truth, genome_id='droAna2')

    def test_balanced(self):
        for panel,seed in SEEDS.items():
            cells = design(random.Random(seed), panel == 'C')
            self.assertEqual(len(cells),1536)
            self.assertEqual(Counter(x[-1] for x in cells),
                             {k:256 if k in CALLABLE else 128 for k in CALLABLE+NEGATIVE})
            self.assertEqual(Counter((x[2],x[3]) for x in cells if x[-1] in CALLABLE),
                             {(a,b):192 for a in '+-' for b in 'FJ'})

    def test_coordinates(self):
        self.assertEqual(compare(self.truth,self.call),'exact')
        for a,b,outcome in [(1195,1227,'close'), (1200,1228,'wrong_cut'), (1194,1222,'wrong_cut')]:
            self.assertEqual(compare(self.truth,dict(self.call,start=str(a),end=str(b))),outcome)

    def test_flip_and_wrong_copy(self):
        self.assertEqual(compare(self.truth,dict(self.call,strand='+')),'wrong_strand')
        self.assertEqual(compare(self.truth,dict(self.call,contig='alt')),'wrong_contig')
        self.assertEqual(compare(self.truth,dict(self.call,end='1200',state='J')),'wrong_state')
        with self.assertRaises(ValueError):
            compare(self.truth,dict(self.call,state='J'))

    def test_missing_and_decoy(self):
        bad = dict(self.truth,valid='0')
        self.assertEqual(compare(bad,self.call),'negative_call')
        self.assertEqual(compare(bad,None),'abstain')
        self.assertEqual(compare(self.truth,None),'miss')

    def test_false_j_and_denominators(self):
        truth = dict(a=self.truth,b=self.truth,c=dict(self.truth,valid='0'),d=self.truth)
        called = dict(a=self.call,b=dict(self.call,end='1200',state='J'),c=self.call)
        _, summary = evaluate('test',truth,called,[])
        self.assertEqual(summary[0][3:], [4,3,3,1,1,1,1,1,33.3333,33.3333,33.3333,100.0])


if __name__ == '__main__':
    unittest.main()

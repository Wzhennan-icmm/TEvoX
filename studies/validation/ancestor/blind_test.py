"""Tests of blind evaluation, independent of prediction and simulation runs."""
from random import Random
import unittest

from blind_bases import compare, row
from blind_generate import small_indels
from blind_latent import ancestral_track
from blind_metrics import compare_arms
from blind_score import classify


class Evaluation(unittest.TestCase):
    def test_indels_recover_latent_columns_without_advancing_rng(self):
        for seed in range(10):
            rng = Random(seed)
            x = 'ATGC'*1413
            seq, ancestor = ancestral_track(rng, x, x)
            self.assertEqual(seq,small_indels(rng,x))
            self.assertEqual(len(seq),len(ancestor))
            self.assertTrue(all(a==b or b=='-' for a,b in zip(seq,ancestor)))

    def test_mask_counts_as_miss_while_insertion_excluded(self):
        c = compare('A'*2400,'-'+'A'*2399,'AN'+'A'*2398)
        self.assertEqual(c['columns'],2399)
        self.assertEqual(c['masked'],1)
        self.assertEqual(c['root_match'],2398)
        self.assertLess(row(c)[-4],100.)
        self.assertEqual(row(c)[-1],100.)

    def test_placement_correctness_and_baseline_preservation(self):
        key = ('L1','Z')
        c = dict(contig='c',state='J',strand='-',start='30',end='30')
        truth = dict(c,valid='1')
        for x, expected in [('30','exact'), ('35','close'), ('36','wrong_cut')]:
            self.assertEqual(classify(truth,dict(c,start=x,end=x)),expected)
        self.assertEqual(classify(dict(truth,valid='0'),c),'negative_call')
        self.assertEqual(classify(truth,dict(c,contig='decoy')),'wrong_contig')
        compare_arms({key:c},{key:c},{})
        with self.assertRaises(ValueError):
            compare_arms({key:c},{key:dict(c,contig='decoy')},{})
        with self.assertRaises(ValueError):
            compare_arms({key:c},{key:c},{key:c})


if __name__=='__main__':
    unittest.main()

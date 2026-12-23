"""Offline consistency checks for the staged simulation and paired scoring."""
from collections import Counter
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import unittest

from blind_generate import design, SEEDS, POS, NEG
from blind_score import classify, evaluate, paired, changes, read, trajectories


class Simulation(unittest.TestCase):
    def test_balanced_targets(self):
        for panel,seed in SEEDS.items():
            data = design(panel,Random(seed))
            self.assertEqual(data,design(panel,Random(seed)))
            n = 96 if panel=='A' else 288
            self.assertEqual(len(data),n)
            self.assertEqual(Counter(r[-1] in POS for r in data),{True:n//2,False:n//2})
            strata = Counter((*r[:4],r[-1] in POS) for r in data)
            self.assertEqual(len(strata),96)
            self.assertEqual(set(strata.values()),{n//96})
            self.assertEqual(Counter(r[4] for r in data),{k:n//4 for k in range(4)})
            for j in (-3,-2):
                self.assertEqual(sum(r[j] in POS for r in data),3*n//4)
            self.assertTrue(any(a in NEG and b in NEG for *_,a,b,c in data))

    def test_per_genome_identity(self):
        with TemporaryDirectory() as d:
            f = Path(d)/'calls.tsv'
            f.write_text('locus_id\tgenome_id\nL1\tU\nL1\tZ\n')
            self.assertEqual(len(read(f,'locus_id genome_id')),2)
            f.write_text(f.read_text()+'L1\tZ\n')
            self.assertRaises(ValueError,read,f,'locus_id genome_id')


class Scoring(unittest.TestCase):
    def setUp(self):
        self.truth = dict(contig='x',strand='-',start='3060',end='3060',state='J',
                          tier='3',valid='1',seeds='1',case='regular',bin='10-19')
        self.call = dict(contig='x',strand='-',start='3060',end='3060',state='J',depth='3',
                         immediate='U,V')

    def test_coordinates(self):
        self.assertEqual(classify(self.truth,self.call),'exact')
        self.assertEqual(classify(self.truth,dict(self.call,start='3065',end='3065')),'close')
        self.assertEqual(classify(self.truth,dict(self.call,start='3066',end='3066')),'wrong_cut')
        self.assertEqual(classify(self.truth,dict(self.call,strand='+')),'wrong_strand')
        self.assertEqual(classify(self.truth,dict(self.call,contig='y')),'wrong_contig')
        self.assertEqual(classify(self.truth,dict(self.call,end='3072',state='F')),'wrong_state')
        self.assertRaises(ValueError,classify,self.truth,dict(self.call,state='F'))

    def test_negatives_and_abstentions(self):
        self.assertEqual(classify(self.truth,None),'miss')
        negative = dict(self.truth,valid='0')
        self.assertEqual(classify(negative,None),'abstain')
        self.assertEqual(classify(negative,self.call),'negative_call')

    def test_coverage(self):
        truth = {(k,g):self.truth for k in 'abcd' for g in 'UVZ'}
        truth['b','Z'] = dict(self.truth,valid='0',case='window')
        calls = {('a','Z'):self.call,('b','Z'):self.call,('d','Z'):dict(self.call,strand='+')}
        details = []
        metrics,bits = evaluate('A','multi','Z',truth,calls,details)
        self.assertEqual(len(details),4)
        self.assertEqual(len(bits),4)
        self.assertEqual(metrics[0][5:13],(4,3,3,1,1,1,2,0))
        self.assertEqual(metrics[0][13:16],(33.3333,33.3333,33.3333))
        self.assertEqual(metrics[0][-2:],(1,1))

    def test_lineage_requires_previous_acceptance(self):
        truth = {('k',g):self.truth for g in 'UVZ'}
        calls = {('k','Z'):self.call}
        with self.assertRaises(ValueError):
            list(trajectories('B',truth,{},calls))
        calls.update({('k',g):dict(self.call,immediate='.') for g in 'UV'})
        row = list(trajectories('B',truth,{},calls))[0]
        self.assertEqual(row[-2:],('U,V','.'))
        calls['k','U'] = dict(self.call,immediate='.',strand='+')
        self.assertEqual(list(trajectories('B',truth,{},calls))[0][-1],'U')

    def test_no_calls_leave_precision_undefined(self):
        truth = {('k',g):self.truth for g in 'UVZ'}
        metrics,bits = evaluate('D','multi','Z',truth,{},[])
        self.assertEqual(metrics[0][13:16],('.',0.,0.))
        self.assertEqual(next(paired('D',bits,bits))[4:],('.','.','.',0))

    def test_paired_changes(self):
        old = {'1':(1,0,0,1,0,False),'2':(1,1,1,0,0,False),'3':(0,1,0,1,0,False)}
        new = {'1':(1,1,1,1,3,True),'2':(1,1,1,0,2,False),'3':(0,0,0,1,0,False)}
        rows = list(paired('A',old,new))
        self.assertEqual([x[4] for x in rows],[50.,50.,50.,100.])
        self.assertEqual(list(changes('A',old,new))[0][4:],(1,0,0,1,1,1))
        self.assertLess(rows[0][-1],2000)
        self.assertEqual(rows,list(paired('A',old,new)))


if __name__=='__main__':
    unittest.main()

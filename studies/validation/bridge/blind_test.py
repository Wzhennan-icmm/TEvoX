"""Fast offline checks for simulation balance, orientation and denominator handling."""
from collections import Counter
import csv
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import unittest

from blind_generate import branches, COUNT, design, generate, NEGATIVE, RC, SEEDS, VALID, W
from blind_score import changes, evaluate, load, outcome, paired


class Panels(unittest.TestCase):
    def test_design(self):
        for panel,seed in SEEDS.items():
            data = design(Random(seed),panel)
            n = 128 if panel=='A' else 512
            self.assertEqual(len(data),n)
            self.assertEqual(data,design(Random(seed),panel))
            cells = Counter((*r[:4],r[4] in VALID) for r in data)
            self.assertEqual(len(cells),128)
            self.assertEqual(set(cells.values()),{n//128})
            slots = Counter(row[5] for row in data)
            self.assertEqual(set(slots),set(COUNT))
            self.assertEqual(slots['absent'],n//8)
            cases = Counter(r[4] for r in data)
            for name in NEGATIVE:
                self.assertEqual(cases[name],n//16)
            for name in VALID:
                self.assertEqual(cases[name],n//8)

    def test_branches(self):
        for frac in (.4,.6):
            for p in (.12,.18,.24,.32):
                s,b = branches(p,frac)
                self.assertAlmostEqual(s+b-4*s*b/3,p)

    def test_generated_queries_and_truth(self):
        def read_fasta(path):
            with path.open() as f:
                return {line.strip()[1:]:next(f).strip() for line in f}
        with TemporaryDirectory() as td:
            root = Path(td)/'A'
            generate(root,'A')
            truth = load(root/'truth.tsv','locus_id')
            meta = load(root/'profiles.tsv','locus_id')
            genome = read_fasta(root/'genome.fa')
            queries = read_fasta(root/'direct.fa')
            helpers = read_fasta(root/'bridge.fa')
            with (root/'bridges.tsv').open() as f:
                bridges = list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(bridges),len(helpers))
            for key,r in truth.items():
                direct = [queries[key+'.'+g] for g in 'ABCD']
                length = int(r['length'])
                self.assertEqual(sorted(map(len,direct)),[2*W]*2+[2*W+length]*2)
                through = [row for row in bridges if row['locus_id']==key]
                self.assertEqual(len(through),int(meta[key]['bridges']))
                for row in through:
                    size = len(helpers[key+'.'+row['genome_id']])
                    self.assertEqual(size,2*W+(length if row['state']=='F' else 0))
                if r['valid']=='1':
                    a,b = int(r['start']),int(r['end'])
                    seq = genome[r['contig']]
                    if r['strand']=='-':
                        a,b = len(seq)-b,len(seq)-a
                        seq = seq.translate(RC)[::-1]
                    self.assertEqual(b-a,length if r['state']=='F' else 0)
                    # Conserved flanks remain closer to the true oriented
                    # template than to a random reverse-complemented window.
                    identity = max(sum(x==y for x,y in zip(q[W-12:W],seq[a-12:a]))+
                                   sum(x==y for x,y in zip(q[-W:-W+12],seq[b:b+12]))
                                   for q in direct)
                    if r['case']!='near_indel':
                        self.assertGreaterEqual(identity,10)


class Scoring(unittest.TestCase):
    def setUp(self):
        self.truth = dict(contig='chr',start='30',end='30',strand='-',state='J',valid='1',
                          case='normal',rate='24',bin='10-19')
        self.r = dict(contig='chr',start='30',end='30',strand='-',state='J',genome_id='droAna2')

    def test_outcomes(self):
        self.assertEqual(outcome(self.truth,None),'miss')
        self.assertEqual(outcome(self.truth,self.r),'exact')
        self.assertEqual(outcome(self.truth,dict(self.r,strand='+')),'wrong_strand')
        self.assertEqual(outcome(self.truth,dict(self.r,start='35',end='35')),'close')
        self.assertEqual(outcome(self.truth,dict(self.r,start='36',end='36')),'wrong_cut')
        self.assertEqual(outcome(self.truth,dict(self.r,end='42',state='F')),'wrong_state')
        self.assertRaises(ValueError,outcome,self.truth,dict(self.r,end='42'))
        self.assertEqual(outcome(dict(self.truth,valid='0'),self.r),'negative_call')

    def test_denominators(self):
        truth = {k:self.truth for k in 'ABC'}
        truth['D'] = dict(self.truth,valid='0')
        profile = dict(availability='two',distant='1',bridges='2',matching='1')
        meta = {k:profile for k in truth}
        calls = {'A':self.r,'B':dict(self.r,end='48',state='F'),'D':self.r}
        _,metrics,_ = evaluate(truth,meta,calls,'base')
        self.assertEqual(metrics[0][3:11],[4,3,3,1,1,1,1,1])
        self.assertEqual(metrics[0][11:],[33.3333]*3+[100.0])
        self.assertRaises(ValueError,evaluate,truth,meta,{'other':self.r},'extra')

    def test_paired_accounting(self):
        bits = dict(old=[(1,0,0,1),(1,1,1,0),(0,1,0,0)],
                    new=[(1,1,1,1),(1,0,0,0),(0,0,0,0)])
        rows = list(paired(bits,'old','new',count=100))
        self.assertEqual(rows,list(paired(bits,'old','new',count=100)))
        self.assertEqual([r[3] for r in rows],[50.,0.,16.6667,100.])
        self.assertLess(rows[0][-1],100)
        self.assertEqual(list(changes(bits,'old','new'))[0][3:],[1,1,0,1])
        empty = dict(x=[(1,0,0,1)])
        self.assertEqual(list(paired(empty,'x','x',count=100))[0][3:],['.','.','.',0])


if __name__=='__main__':
    unittest.main()

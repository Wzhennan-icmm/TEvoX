"""Annotation-independent whole-assembly discovery, arbitration and replay."""
import csv
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_discover as d

CXX=os.getenv('CXX','c++')


def evidence(**fields):
    r=dict(control='ctrl',chrom='chr',left_cut=2000,left_max=2000,right_cut=2000,right_max=2000,
           first_contig='a',first_start=1200,first_end=1300,first_strand='+',
           second_contig='b',second_start=700,second_end=800,second_strand='-',
           crossings=1,endpoint_error=2,matching=90,inner=91,outer=210,near_ed=30,far_ed=70,mask=0)
    r.update(fields)
    return r


class Discovery(unittest.TestCase):
    def test_trace_with_insertions_and_deletions(self):
        measure=d.trace('500=8D90=10I5D500=',0,80,1100,1183)
        self.assertEqual(measure(500,600),(588,678,90,100,300))
        self.assertEqual(d.trace('500=100I500=',0,0,1100,1000)(500,600),(500,500,0,100,300))
        for path in ['1000M','999=','1000=0X','1000=x']:
            with self.assertRaises(ValueError):
                d.trace(path,0,0,1000,1000)

    def test_abstentions_and_ties(self):
        for decision,changes in [('STRICT',{}),('RESCUE',dict(near_ed=43)),
                                 ('CONTROL_MISMATCH',dict(far_ed=140)),
                                 ('NONUNIQUE_OR_UNMAPPED',dict(crossings=2)),
                                 ('DISCORDANT',dict(left_max=2026)),('MASKED',dict(mask=1)),
                                 ('CARRIER_MISMATCH',dict(matching=49))]:
            self.assertEqual(d.tier(evidence(**changes)),decision)
        self.assertIsNone(d.window(b'AAANAAA',3,4,'+',3))
        self.assertIsNone(d.window(b'AAAAAAA',3,4,'+',4))

    def test_competing_and_chained_intervals(self):
        a=evidence()
        self.assertEqual(d.reconcile([a]),'SINGLE')
        self.assertEqual(d.reconcile([a,a]),'COMPETITION')
        b=evidence(control='c2',second_strand='+')
        self.assertEqual(d.reconcile([a,b]),'CONFLICT')
        c=evidence(control='c3',first_start=1260,first_end=1360,second_start=760,second_end=860)
        e=evidence(control='c4',first_start=1320,first_end=1420,second_start=820,second_end=920)
        self.assertEqual(len(d.components([a,c,e])),1)
        self.assertEqual(d.reconcile([a,c,e]),'CONFLICT')
        self.assertEqual(len(d.components([a,e])),2)

    @unittest.skipUnless(shutil.which(CXX),'C++17 compiler required')
    def test_synthetic_reverse_and_replay(self):
        rng=random.Random(232)
        def dna(n):
            return ''.join(rng.choices('ACGT',k=n))
        def rev(s):
            return s.encode().translate(d.COMP)[::-1].decode()
        short=dna(6000)
        long=short[:3000]+dna(125)+short[3000:]
        neg=dna(6000)
        duplicate=neg[:3000]+dna(80)+neg[3000:]
        with tempfile.TemporaryDirectory() as work:
            p=Path(work)
            binary=p/'scan'
            subprocess.run([CXX,'-std=c++17','-O2',ROOT/'scripts/tevox_discover_scan.cpp',
                            '-o',binary],check=True)
            for k,s in [('a',long),('b',rev(long)),('c',short),('e',rev(short))]:
                extra='>copy1\n'+duplicate+'\n>copy2\n'+duplicate if k in 'ab' else '>dup\n'+neg
                (p/k).write_text('>'+k+'\n'+s+'\n'+extra+'\n')
            (p/'map').write_text('a\t6125\t0\t6125\t-\tb\t6125\t0\t6125\t6125\t6125\t60\t'
                                 'tp:A:P\tcg:Z:6125=\n')
            cmd=[sys.executable,'-B',d.__file__]
            subprocess.run(cmd+['--scanner',binary,'--carrier',f'a={p}/a','--carrier',f'b={p}/b',
                                '--control',f'c={p}/c','--control',f'e={p}/e','--paf',p/'map',
                                '--output',p/'out'],check=True)
            rows=list(d.read(p/'out/coords.tsv',d.COORDS))
            self.assertEqual([(r['sample'],r['strand'],r['tier']) for r in rows],
                             [('a','+','STRICT'),('b','-','STRICT')])
            with (p/'out/alleles.tsv').open() as f:
                a,b=csv.DictReader(f,delimiter='\t')
            self.assertEqual(a['body'],b['body'])
            self.assertEqual(len(a['body']),125)
            self.assertTrue(all(g.chrom!='dup' for g in d.collect(p/'out/left.gz',['c','e'])))
            subprocess.run(cmd+['--replay',p/'out','--output',p/'replay'],check=True)
            for name in ['coords.tsv','calls.tsv','votes.tsv','summary.tsv']:
                self.assertEqual((p/'out'/name).read_bytes(),(p/'replay'/name).read_bytes())


if __name__=='__main__':
    unittest.main()

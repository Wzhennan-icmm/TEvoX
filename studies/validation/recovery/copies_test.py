import random
from pathlib import Path
import tempfile
import unittest

import copies
from copies_coding import project
from copies_long import positions,HITS,PROBES


class CopyTests(unittest.TestCase):
    def test_overlap_and_conservative_labels(self):
        rng=random.Random(1033)
        def dna():
            return ''.join(rng.choices('ACGT',k=70))
        l,r=dna(),dna()
        records=[('k','a','x',0,20,'+','X+',l,r,dna()),
                 ('k','a','x',2000,2020,'+','X+',dna(),dna(),dna()),
                 ('k','b','x',0,20,'+','VETO',l,r,dna()),
                 ('k','c','z',0,20,'+','X+',l,dna(),dna())]
        with tempfile.TemporaryDirectory() as p:
            d=Path(p)
            copies.evidence(records,d)
            rows=copies.score(d,d)
            self.assertEqual(len({x[2] for x in rows}),2)
            self.assertEqual([x[3] for x in rows],['VETO']*3+['X+'])

    def test_low_complexity(self):
        self.assertEqual(copies.words('AC'*120),set())
        self.assertEqual(copies.words('ACGNNNNNNNNNNNT'),set())

    def test_asymmetric_flip(self):
        seq=bytearray(b'A'*300+b'G'*80+b'C'*300)
        self.assertEqual(copies.contexts(seq,300,380,'-'),('G'*240,'T'*240))

    def test_reverse_lift(self):
        for z in '+-':
            line=f'k 2020 0 2020 {z} chr 9999 10 2031 2020 2021 60 cg:Z:500=1D1520='
            self.assertEqual(project(line,12),['chr',z,1011,1031,1015,1027,20,12,60])

    def test_ambiguous_and_discordant_arms(self):
        with tempfile.TemporaryDirectory() as p:
            d=Path(p)
            copies.write(d/'probes.tsv',PROBES,
                         [['k','carrier',g,60,60,25,'READY'] for g in ('yakuba','erecta')])
            hits=[['k',g,s,'a','x','+',pos,60,58,90] for g in ('yakuba','erecta')
                  for s,pos in [('left',100),('right',125)]]
            copies.write(d/'hits.tsv.gz',HITS,hits)
            self.assertEqual(len(positions(d)),1)
            hits[-1][5]='-'
            copies.write(d/'hits.tsv.gz',HITS,hits)
            self.assertFalse(positions(d))
            hits[-1][5]='+'
            hits.append(hits[-1].copy())
            hits[-1][6]=126
            copies.write(d/'hits.tsv.gz',HITS,hits)
            self.assertFalse(positions(d))


if __name__=='__main__':
    unittest.main()

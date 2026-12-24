"""Regression tests against an independent full edit DP."""
from pathlib import Path
from tempfile import TemporaryDirectory
import random
import subprocess
import unittest
from dispersal import Annotations


def distances(q,t):
    # Longest optimal suffix for each end, with target prefix free.
    row = [(i,0) for i in range(len(q)+1)]
    for c in t:
        prev,row = row,[(0,0)]
        for i,b in enumerate(q,1):
            row.append(min((row[-1][0]+1,row[-1][1]),
                           (prev[i][0]+1,prev[i][1]-1),
                           (prev[i-1][0]+(b!=c),prev[i-1][1]-1)))
        yield row[-1]


def reverse(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


class Dispersal(unittest.TestCase):
    def test_label_and_veto(self):
        with TemporaryDirectory() as tmp:
            f = Path(tmp)/'a.bed'
            f.write_text('chr 10 100 1 0 - A X\nchr 99 114 2 0 + TART_DV X\n'
                         'chr 55 80 3 0 + B X\nchr 195 220 4 0 + DNAREP1_DM X\n')
            idx = Annotations(f)
            self.assertEqual(idx.label('chr',8,28,'+'),'A-')
            self.assertEqual(idx.label('chr',7,27,'+'),'PARTIAL')
            self.assertEqual(idx.label('chr',10,30,'-'),'A+')
            self.assertEqual(idx.label('chr',56,79,'+'),'PARTIAL')
            self.assertEqual(idx.label('chr',79,100,'-'),'VETO')
            self.assertEqual(idx.label('chr',195,220,'-'),'VETO')
            self.assertEqual(idx.label('chr',114,195,'-'),'.')

    def test_scan(self):
        rng = random.Random(89)
        def dna(n):
            return ''.join(rng.choices('ACGT',k=n))
        with TemporaryDirectory() as tmp:
            f,exe = Path(tmp)/'panel',Path(tmp)/'scan'
            subprocess.run(['c++','-std=c++17',Path(__file__).with_name('dispersal.cpp'),
                            '-o',exe],check=True)
            for n in (19,36,61):
                a = dna(n)
                b = a[:9]+'AG'+a[9:]
                m = len(b)
                f.write_text(f'k {a} {b}\n')
                for i in range(8):
                    t = dna(32)+a[:12]+dna(i)+a[12:]+dna(32)
                    if i%2:
                        t = reverse(t)
                    choices = []
                    for strand,x,y in [('+',a,b),('-',reverse(a),reverse(b))]:
                        for j,((u,r),(v,s)) in enumerate(zip(distances(x,t),distances(y,t)),1):
                            if 3*u<=n and 3*v<=m:
                                choices.append((max(u*m,v*n),u+v,strand,j,min(r,s),u,v))
                    _,_,strand,j,r,u,v = min(choices)
                    # Hard reset at N, and a second optimal hit in the next bin.
                    seq = t+'N'*(50000-len(t))+t
                    lines = subprocess.check_output([exe,f],input='>c\n'+seq+'\n',text=True).splitlines()
                    self.assertEqual(len(lines),3)
                    for pos,line in zip((0,50000),lines[1:]):
                        self.assertEqual(line.split(),list(map(str,['k','c',pos+j+r,pos+j,strand,n,m,u,v])))


if __name__=='__main__':
    unittest.main()

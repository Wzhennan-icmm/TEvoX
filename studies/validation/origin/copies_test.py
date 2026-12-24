"""Independent sequence-level checks for the dispersed-copy validation."""
import os
import random
import subprocess
import tempfile
import unittest
from pathlib import Path

from copies import pair_features, rc, shuffle_pair
from copies_focus import ending_distance


class CopyTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.root=Path(cls.tmp.name)
        for tool in ('scan','edit'):
            source=Path(__file__).with_name('copies_'+tool+'.cpp')
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-Wall','-Wextra','-Werror',
                            str(source),'-o',str(cls.root/tool)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def search(self,tool,a,b,seqs):
        path=self.root/'query.tsv'
        path.write_text('Test\t'+a+'\t'+b+'\n')
        genome=''.join('>'+c+'\n'+s+'\n' for c,s in seqs.items())
        result=subprocess.run([str(self.root/tool),str(path)],input=genome,text=True,
                              capture_output=True,check=True)
        return [r.split('\t') for r in result.stdout.splitlines() if not r.startswith('#')]

    def test_profile_no_missed_endpoints(self):
        rng=random.Random(8319085)
        dna=lambda n: ''.join(rng.choices('ACGT',k=n))
        for n in [19,31,55,63]:
            a=dna(n)
            b=a[:11]+dna(3)+a[14:]
            s=dna(13)+a[2:]+dna(7)+'N'+rc(a[:15]+dna(2)+a[15:])+dna(12)
            observed=self.search('edit',a,b,{'F':s.lower()})
            expected=[]
            for z in ('+','-'):
                for i in range(1,len(s)+1):
                    d=[ending_distance(p if z=='+' else rc(p),s[:i]) for p in [a,b]]
                    if max(d)<=18:
                        expected.append(['Test','F',str(i),z,*map(str,d)])
            self.assertEqual(observed,expected)

    def test_hosts_masks_and_reverse_copies(self):
        rng=random.Random(201933)
        dna=lambda n: ''.join(rng.choices('ACGT',k=n))
        a=dna(55)
        b=''.join(rng.choice(sorted(set('ACGT')-{v})) if i in (12,30,42) else v
                  for i,v in enumerate(a))
        flank=dna(120)
        seqs={'F':flank+a+dna(120), 'D':dna(120)+rc(a)+dna(120),
              'H':flank+a+dna(120),'C':dna(120)+a+dna(120),
              'E':dna(120)+a+dna(120),'N':'N'*120+a+dna(120)}
        raw=self.search('scan',a,b,seqs)
        hits=[(c,z,*map(int,s)) for _,c,z,*s in raw]
        self.assertEqual({c:z for c,z,*_ in hits}['D'],'-')
        mask={('E',0):[(120,175,'TART_DV')]}
        data={c:s.encode() for c,s in seqs.items()}
        observed=pair_features('test',(a,b),'A',data,('F',120,175,'+'),mask,hits)
        self.assertEqual({h[2]:h[9] for h in observed},
                         dict(F='SOURCE',D='DISTINCT',H='HOST',C='DISTINCT',E='MASKED',N='NO_FLANK'))
        self.assertFalse(self.search('scan',a,b,{'X':dna(300)}))

    def test_composition(self):
        rng=random.Random(172)
        a,b='ATCGTACCATTTACGTACTAGCTA','AACGCAAGTCAGAACATGCATAAAA'
        x,y=shuffle_pair(a,b,rng)
        self.assertEqual(sorted(zip(a,b)),sorted(zip(x,y)))
        self.assertEqual(sorted(y),sorted(b))


if __name__=='__main__':
    unittest.main()

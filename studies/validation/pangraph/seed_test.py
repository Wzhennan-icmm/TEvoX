"""Independent exhaustive check of the rolling terminal-pair index."""
import random
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from seed_group import rc


def brute(seq):
    for x in range(2,len(seq)-51):
        arm=rc(seq[x:x+10])
        for y in range(x+50,min(len(seq)-2,x+500)+1):
            if seq[y-10:y]!=arm or 'N' in seq[x:y]:continue
            w=max((k for k in range(2,min(x,len(seq)-y,10)+1)
                   if 'N' not in seq[x-k:x] and seq[x-k:x]==seq[y:y+k]),default=0)
            if w and all(sum(seq[i]==seq[i+k] for i in range(x,y-k))*4<3*(y-x-k) for k in range(1,13)):
                yield x,y,w


class Inverted(unittest.TestCase):
    def test_index(self):
        gen=random.Random(121)
        def dna(n):
            return ''.join(gen.choices('ACGT',k=n))
        data={}
        for i,n in enumerate([49,50,51,90,499,500,501]):
            t=dna(10)
            u=dna(2+i)
            seq=dna(44)+u+t+dna(n-20)+rc(t)+u+dna(68)
            data['c'+str(i)]=seq
            data['n'+str(i)]=seq[:75]+'N'+seq[76:]
            data['r'+str(i)]=rc(seq)
        data['repeat']='ACGT'*170
        with TemporaryDirectory() as tmp:
            exe=Path(tmp)/'check'
            subprocess.run(['c++','-O2','-Wall','-Wextra','-Werror','-std=c++17',
                            Path(__file__).with_name('seed_scan.cpp'),'-o',exe],check=True)
            q=''.join('>'+k+' details\n'+s.lower()+'\n' for k,s in data.items())
            out=subprocess.check_output([exe],text=True,input=q)
            found=sorted((c,*map(int,b)) for c,*b in (r.split() for r in out.splitlines()))
            expected=sorted((c,*h) for c,s in data.items() for h in brute(s))
            self.assertGreaterEqual(len(expected),10)
            self.assertEqual(found,expected)


if __name__=='__main__':
    unittest.main()

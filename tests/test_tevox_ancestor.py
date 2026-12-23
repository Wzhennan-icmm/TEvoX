"""The ancestral probe cannot replace observed or independent support."""
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_ancestor as anc


def hit(g,kind='native',strand='+',start=10000,primary=True,body=0):
    n=2400+body
    m=dict(query=g,kind=kind,source=g,width=body)
    h=[g,n,0,n,strand,'chr',100000,start,start+n,n,n,60 if primary else 5,
       'tp:A:P' if primary else 'tp:A:S',f'cg:Z:{n}=']
    return m,list(map(str,h))


def decide(rows,groups=None,mask=False):
    return anc.assess(rows,30,lambda *_:mask,groups or {})


class Evidence(unittest.TestCase):
    def test_no_double_count(self):
        self.assertEqual(decide([hit('root','probe'),hit('outer','probe')])[0],'NO_OBSERVED_SPAN')
        self.assertEqual(decide([hit('A'),hit('root','probe')])[0],'SHORT_CONTEXT')
        self.assertEqual(decide([hit('A'),hit('B')])[0],'NO_ANCESTRAL_SPAN')

    def test_strand(self):
        for strand in '+-':
            for width in [0,30]:
                status,row=decide([hit(g,kind,strand,body=width)
                                   for g,kind in [('A','native'),('B','native'),('root','probe')]])
                self.assertEqual(status,'CHECK')
                self.assertEqual((row['state'],row['end']-row['start'],row['strand']),
                                 ('F' if width else 'J',width,strand))
                self.assertEqual(row['observed'],'A,B')

    def test_related_panels(self):
        seq=[hit('M'),hit('N'),hit('root','probe')]
        self.assertEqual(decide(seq,{'M':'shared','N':'shared'})[0],'SHORT_CONTEXT')
        self.assertEqual(decide(seq,{'M':'one','N':'two'})[0],'CHECK')

    def test_competitor_and_conflicting_state(self):
        initial=[hit('A'),hit('B'),hit('root','probe')]
        self.assertEqual(decide(initial+[hit('A',primary=False,start=30000)])[0],'COMPETITOR')
        self.assertEqual(decide(initial+[hit('C',body=30)])[0],'STATE_CONFLICT')
        self.assertEqual(decide(initial,mask=True)[0],'MASKED')
        self.assertEqual(decide(initial+[hit('C',strand='-')])[0],'MULTIPLE')

    def test_probe_does_not_move_boundary(self):
        rows=[hit('A'),hit('B'),hit('root','probe',start=10003),hit('outer','probe',start=10003)]
        self.assertEqual(decide(rows)[1]['start'],11200)


@unittest.skipUnless(shutil.which('c++'),'C++17 optional')
class Ancestry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work=tempfile.TemporaryDirectory()
        cls.exe=Path(cls.work.name)/'infer'
        source=Path(anc.__file__).with_name('tevox_ancestor_scan.cpp')
        subprocess.run(['c++','-std=c++17','-O2',source,'-o',cls.exe],check=True)
        cls.seq=''.join(random.Random(24267).choices('ACGT',k=1200))

    @classmethod
    def tearDownClass(cls):
        cls.work.cleanup()

    def infer(self,entries):
        text=''.join(f'X {g} {group} {left} {self.seq}\n' for g,group,left in entries)
        data=subprocess.run([self.exe],input=text,capture_output=True,text=True,check=True)
        return {t[1]:t for t in (line.split('\t') for line in data.stdout.splitlines())}

    def test_ties_and_missing(self):
        a='A'*1200
        b='C'*1200
        self.assertEqual(self.infer([('A',0,a),('B',0,b)])['root'][-1],'N'*1200+self.seq)
        with self.assertRaises(subprocess.CalledProcessError):
            self.infer([('A',0,a),('A',0,b)])
        with self.assertRaises(subprocess.CalledProcessError):
            self.infer([('A',0,a[:-1])])

    def test_two_separate_outer_groups(self):
        entries=[(g,0,self.seq) for g in 'ABC']
        entries.extend((g,1,self.seq) for g in 'MN')
        self.assertNotIn('outer',self.infer(entries))
        entries.append(('Q',2,self.seq))
        self.assertEqual(self.infer(entries)['outer'][-1],self.seq[::-1]+self.seq)

    def test_substitution_and_affine_gap(self):
        s=self.seq
        leaf=s[:65]+('A' if s[65]!='A' else 'C')+s[66:]
        b=s[:250]+'TTT'+s[250:-3]
        r=self.infer([('A',0,leaf),('B',0,b),('C',0,s),('D',0,s)])['root']
        self.assertEqual(r[2],'A')
        self.assertEqual(r[-1],s[::-1]+s)
        self.assertEqual(int(r[4]),1)


if __name__=='__main__':
    unittest.main()

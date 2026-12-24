import csv
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_nonauto as n


def panel():
    rng=random.Random(2400)
    def dna(length):
        return ''.join(rng.choices('ACGT',k=length))
    t=dna(10)
    body=t+dna(66)+n.rc(t)
    for i in range(8):
        a,b=dna(120),dna(120)
        start=100+90000*i
        yield ['Z',str(i),'A','c',start,start+len(body),'+','carrier' if i<2 else 'copy',
               a,body,a[-6:]+b[6:],str(i),'.',0,0,0]


class Review(unittest.TestCase):
    def test_null(self):
        self.assertAlmostEqual(n.tail([.1,.2,.3],2),.098)
        self.assertAlmostEqual(n.tail([.04,.2],1),.232)
        self.assertAlmostEqual(n.tail([.2]*10,10),.2**10)
        self.assertEqual(n.tail([0.,1.],2),0)
        self.assertEqual(n.tail([],0),1)

    def test_filters(self):
        self.assertTrue(n.simple('GAC'*12))
        self.assertFalse(n.simple(list(panel())[0][9]))
        self.assertTrue(n.coding('GAC'*150))
        self.assertFalse(n.coding('GAC'*149))
        self.assertFalse(n.identity('A'*65,'A'*80))
        self.assertAlmostEqual(n.identity('ACGT'*10,'ACGT'*9),.9)

    def test_end_coordinates(self):
        r=dict(zip(n.PANEL,next(panel())))
        a,b,c=n.ends(r)
        self.assertEqual(int(a[2])&1,1)
        self.assertTrue(int(b.split(',')[2]) & (1<<4))
        self.assertEqual(len(c.split(',')),9)
        z=dict(r,left=n.rc(r['right']),body=n.rc(r['body']),right=n.rc(r['left']))
        x,y,p=n.ends(z)
        self.assertEqual(int(x[2])&1,1)
        self.assertEqual(y.split(',')[::-1],b.split(','))
        self.assertEqual(p,c)

    def test_components(self):
        rows=[dict(zip(n.PANEL,r)) for r in panel()]
        rows[3]['start']=rows[2]['start']+120
        rows[3]['end']=rows[2]['end']+120
        rows[4]['block']=rows[3]['block']
        for arm in ('left','right'): rows[5][arm]=rows[4][arm]
        merged=n.components(rows)
        self.assertEqual(len({merged[str(i)] for i in range(2,6)}),1)
        self.assertEqual(len(set(merged.values())),5)

    def test_controls(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            for column,value,status in ((13,1,'CARRIER_STOP'),(14,1,'CARRIER_STOP'),
                    (15,1,'SATURATED'),(12,'PARTIAL','CARRIER_STOP'),
                    (12,'TART_DV','CARRIER_STOP'),(12,'DNAREP1_DM','CARRIER_STOP')):
                data=list(panel())
                data[0][column]=value
                n.write(d/'panel',n.PANEL,data)
                n.measure(d/'panel',d)
                self.assertEqual(n.replay(d/'features.tsv.gz',d),{status:1})

    def test_validation(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            for idx,bad in [(8,'A'*119),(9,'G'*50),(6,'?'),(15,2),(1,'1')]:
                data=list(panel())
                data[0][idx]=bad
                n.write(d/'panel',n.PANEL,data)
                with self.assertRaises(ValueError):n.measure(d/'panel',d)

    def test_replay(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            a=list(panel())
            b=[['Z2',*x[1:]] for x in a]
            n.write(d/'p',n.PANEL,a+b)
            cmd=[sys.executable,'-B',n.__file__]
            subprocess.run([*cmd,'--panel',d/'p','--output',d/'a'],check=True)
            subprocess.run([*cmd,'--replay',d/'a','--output',d/'b'],check=True)
            for f in (d/'a').iterdir():self.assertEqual(f.read_bytes(),(d/'b'/f.name).read_bytes())
            self.assertEqual([r['disposition'] for r in n.read(d/'b/summary.tsv',n.SUMMARY)],
                             ['INVERTED_REVIEW']*2)
            with (d/'b/families.tsv').open() as f:
                self.assertEqual({r['component'] for r in csv.DictReader(f,delimiter='\t')},{'Z'})
            n.write(d/'b/consensus.tsv',n.CONSENSUS,[])
            with self.assertRaises(ValueError):
                n.replay(d/'b/features.tsv.gz',d/'b')


if __name__=='__main__':
    unittest.main()

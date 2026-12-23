"""Adversarial repeat-copy checks for tevox-copy."""
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_copy as copy
from tevox_copy import Region


def row(side,d,edge,sign='+',name='target',mq=60,clip=0):
    x,y = (0,1200-clip) if side=='L' else (clip,1200)
    if (side=='L')==(sign=='+'):
        a,b = edge-d-1200,edge-d-clip
    else:
        a,b = edge+d+clip,edge+d+1200
    return list(map(str,['query',1200,x,y,sign,name,100000,a,b,y-x,y-x,mq,
                         'tp:A:P' if mq else 'tp:A:S']))


def anchor(side,d,edge,**kwargs):
    return copy.parse(row(side,d,edge,**kwargs),side=='L',d)


def case(sign='+'):
    table = {}
    for side,x in zip('LR',[40000,40500] if sign=='+' else [40500,40000]):
        for d in copy.OFFSETS[:3]:
            table[0,side,d] = [anchor(side,d,x,sign=sign)]
    return table


class Copy(unittest.TestCase):
    def test_clip_and_reverse(self):
        for sign in '+-':
            table = case(sign)
            for side,x in zip('LR',[40000,40500] if sign=='+' else [40500,40000]):
                table[0,side,0] = [anchor(side,0,x,sign=sign,clip=8)]
                self.assertIsNone(anchor(side,0,x,sign=sign,clip=9))
            self.assertEqual(copy.project(table,0,{})[:2],(Region('target',40000,40500,sign),'OK'))

    def test_resolve_both_nonprimary_boundaries(self):
        table = case()
        for side,x in zip('LR',[40000,40500]):
            table[0,side,0] = [anchor(side,0,x,name='distractor'),anchor(side,0,x,mq=0)]
        self.assertEqual(copy.project(table,0,{})[0],Region('target',40000,40500))
        table[0,'L',0].reverse()
        self.assertEqual(copy.project(table,0,{})[0],Region('target',40000,40500))

    def test_tandem_and_chain_competitors(self):
        table = case()
        table[0,'R',0].append(anchor('R',0,40610,mq=0))
        self.assertEqual(copy.project(table,0,{})[1],'R_COMPETITOR')
        table = case()
        for d in copy.OFFSETS[:3]:
            table[0,'R',d].append(anchor('R',d,40500,name='other',mq=0))
        self.assertEqual(copy.project(table,0,{})[1],'R_NONUNIQUE')
        table[0,'R',0].extend([None]*copy.CAP)
        self.assertEqual(copy.project(table,0,{})[1],'R_CAPPED')

    def test_conflict_and_weak_far_hits(self):
        for kw in (dict(name='other'),dict(sign='-')):
            table = case()
            table[0,'R',8000] = [anchor('R',8000,40500,**kw)]
            self.assertEqual(copy.project(table,0,{})[1],'R_CONFLICT')
        table = case()
        table[0,'L',4000] = [None]
        self.assertEqual(copy.project(table,0,{})[1],'L_TOO_FEW')
        for mq in [0,29,255]:
            table = case()
            for d in (1500,4000):
                table[0,'L',d] = [anchor('L',d,40000,mq=mq)]
            self.assertEqual(copy.project(table,0,{})[1],'L_NONUNIQUE')

    def test_gap_immediately_between_tiles(self):
        mask = {'target':[(38799,38800)]}
        self.assertEqual(copy.project(case(),0,mask)[1],'L_CONFLICT')
        self.assertEqual(copy.project(case(),0,{'target':[(40000,40001)]})[1],'OK')
        with TemporaryDirectory() as d:
            path = Path(d)/'tiles.fa'
            copy.tiles({'c':b'A'*38799+b'N'+b'A'*1200+b'G'*500+b'T'*30000},
                       {'s':Region('c',40000,40500)},path)
            data = path.read_bytes()
            self.assertIn(b'>q0L0\n',data)
            self.assertNotIn(b'>q0L1500\n',data)
            self.assertNotIn(b'GGGG',data)

    def test_no_merging_duplicate_ids_or_nesting(self):
        copies = {'a':Region('x',0,100),'b':Region('x',20,120,'-'),
                  'c':Region('x',0,10),'d':Region('y',0,100)}
        self.assertEqual(copy.collisions(copies),{'a','b'})

    def test_misordered_or_different_chromosome(self):
        for name,edge,reason in [('target',39999,'NO_ORDER'),('other',40500,'DISCORDANT')]:
            table = case()
            for d in copy.OFFSETS[:3]:
                table[0,'R',d] = [anchor('R',d,edge,name=name)]
            self.assertEqual(copy.project(table,0,{})[:2],(None,reason))

    def test_roundtrip_and_collisions(self):
        intervals = {'a':Region('s',1000,1500),'b':Region('s',1000,1500),
                     'c':Region('s',3000,3500),'d':Region('s',5000,5500)}
        forward = {k:copy.project(case(),0,{}) for k in intervals}
        checks = {k:('1.0','OK') for k in intervals}
        back = {k:(r,'OK',forward[k][2]) for k,r in intervals.items()}
        back['d'] = (Region('s',5011,5511),'OK',forward['d'][2])
        with TemporaryDirectory() as d:
            counts = copy.finalize(intervals,forward,checks,back,Path(d))
            self.assertEqual(counts,{'TARGET_COLLISION':3,'ROUNDTRIP':1})
        forward['b'] = (Region('other',1000,1500),'OK',forward['b'][2])
        with TemporaryDirectory() as d:
            counts = copy.finalize(intervals,forward,checks,back,Path(d))
            self.assertEqual(counts,{'TARGET_COLLISION':2,'SOURCE_COLLISION':1,'ROUNDTRIP':1})

    def test_invalid_paf(self):
        for i,v in [(1,'1201'),(4,'?'),(9,'1201'),(11,'256')]:
            p = row('L',0,40000)
            p[i] = v
            with self.assertRaises(ValueError):
                copy.parse(p,True,0)

    @unittest.skipUnless(shutil.which('minimap2'),'requires minimap2')
    def test_real_mapper_copies_and_decoys(self):
        rng = random.Random(31313)
        def seq(n):
            return bytes(rng.choices(b'ACGT',k=n))
        chrom = seq(50000)
        repeat = chrom[23600:26400]
        decoy = seq(23600)+repeat+seq(23600)
        reverse = chrom.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/'s.fa').write_bytes(b'>src\n'+chrom+b'\n')
            (d/'bed').write_text('src\t24800\t25200\tT\n')
            for label,other in [('unique',decoy),('duplicate',chrom)]:
                (d/'t.fa').write_bytes(b'>dst\n'+reverse+b'\n>decoy\n'+other+b'\n')
                subprocess.run([sys.executable,copy.__file__,'--source',d/'s.fa','--target',d/'t.fa',
                                '--bed',d/'bed','--output',d/label,'--threads','1'],
                               capture_output=True,check=True)
                call = (d/label/'audit.tsv').read_text().splitlines()[1].split('\t')
                if label=='unique':
                    self.assertEqual(call[4:8],['dst','24800','25200','-'])
                    self.assertEqual(call[-1],'PASS')
                else:
                    self.assertNotEqual(call[-1],'PASS')


if __name__=='__main__':
    unittest.main()

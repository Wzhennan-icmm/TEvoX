"""Unit tests for reciprocal interval validation."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_remap as remap
from tevox_remap import Region


def paf(a, b, sign='+', chrom='c', mq=60, x=0, y=1200, matches=1200, primary=True):
    return list(map(str,['q',1200,x,y,sign,chrom,10000,a,b,matches,1200,mq,
                         'tp:A:P' if primary else 'tp:A:S']))


class Remap(unittest.TestCase):
    def test_both_directions_and_clipping(self):
        hits = {'q0L':[paf(10,1207,y=1197)],'q0R':[paf(1314,2510,x=4)]}
        self.assertEqual(remap.project(hits,0),(Region('c',1210,1310),'OK'))
        hits = {'q0L':[paf(1313,2510,'-',y=1197)],'q0R':[paf(10,1206,'-',x=4)]}
        self.assertEqual(remap.project(hits,0),(Region('c',1210,1310,'-'),'OK'))

    def test_near_equal_competitor(self):
        a=paf(0,1200)
        b=paf(2010,3210,mq=0,matches=1140,primary=False)
        for group in [[a,b],[b,a]]:
            self.assertEqual(remap.boundary(group,True),(None,'AMBIGUOUS'))
        for q in [0,29,255]:
            self.assertIsNone(remap.boundary([paf(0,1200,mq=q)],False)[0])

    def test_missing_discordant_and_overlapping(self):
        a=paf(0,1200)
        for r in [[],[paf(1400,2600,chrom='d')],[paf(1400,2600,'-')],
                  [paf(1400,2600,x=9)],[paf(1180,2380)],[paf(1200,2400)]]:
            self.assertIsNone(remap.project({'q0L':[a],'q0R':r},0)[0])

    def test_body(self):
        reg=Region('c',0,100)
        ref={'c':b'AC'+b'A'*98}
        for seq,reason in [(b'A'*100,'OK'),(b'N'*100,'GAP'),(b'C'*100,'BODY')]:
            self.assertEqual(remap.check_body(ref,{'c':seq},reg,reg)[1],reason)
        self.assertEqual(remap.check_body(ref,ref,reg,Region('c',0,79))[1],'LENGTH')
        self.assertEqual(remap.body(ref,Region('c',0,2,'-')),b'GT')

    def test_roundtrip(self):
        a=Region('c',80,200)
        b=Region('d',400,520,'-')
        for c in [Region('e',80,200,'-'),a,Region('c',69,200,'-')]:
            self.assertEqual(remap.roundtrip(a,b,c),'ROUNDTRIP')
        self.assertEqual(remap.roundtrip(a,b,Region('c',90,190,'-')),'PASS')

    def test_no_body_in_queries(self):
        with TemporaryDirectory() as directory:
            path=Path(directory)/'q'
            remap.anchors({'c':b'A'*1200+b'GGG'+b'T'*1200},{'x':Region('c',1200,1203)},path)
            self.assertEqual(path.read_bytes().splitlines(),[b'>q0L',b'A'*1200,b'>q0R',b'T'*1200])

    def test_bad_bed(self):
        with TemporaryDirectory() as directory:
            p=Path(directory)/'x'
            for text in ['','c\t0\t1\ta\n'*2,'c\t-1\t1\ta','c\t0\t10\tx','c\t0\t1\tx y']:
                p.write_text(text)
                with self.assertRaises(ValueError):
                    remap.bed(p,{'c':b'A'})


if __name__=='__main__':
    unittest.main()

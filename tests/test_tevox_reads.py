"""Independent tests for PAF coordinates, query deduplication and allele conflicts."""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import subprocess
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_reads as r


def alignment(q,cigar='1400=',strand='+',start=400,quality=60):
    ops=[(int(n),op) for n,op in re.findall(r'(\d+)([=XID])',cigar)]
    n=sum(l for l,o in ops)
    ql=sum(l for l,o in ops if o!='D')
    tl=sum(l for l,o in ops if o!='I')
    same=sum(l for l,o in ops if o=='=')
    return dict(zip(r.ALIGN,map(str,[q,ql,0,ql,strand,'c',8000,start,start+tl,same,n,quality,'P',cigar])))


def line(t):
    return '\t'.join([*(t[c] for c in r.ALIGN[:12]),'tp:A:'+t['primary'],'cg:Z:'+t['cigar']])+'\n'


class ReadTest(unittest.TestCase):
    def test_both_directions(self):
        for z in '+-':
            row=alignment('q',strand=z)
            self.assertEqual(r.score(row,1000,1214)[-4:],[214,214,214,'LONG'])
            self.assertEqual(r.score(row,1000,1000)[-4:],[0,0,0,'SHORT'])

    def test_shifted_and_large_indels(self):
        self.assertEqual(r.score(alignment('a','600=214D600='),1000,1214)[-1],'OPPOSING_LENGTH')
        self.assertEqual(r.score(alignment('a','612=214I600='),1000,1000)[-1],'OPPOSING_LENGTH')
        self.assertEqual(r.score(alignment('a','600=150X650='),1000,1214)[-1],'UNRESOLVED')
        self.assertEqual(r.score(alignment('a','600=12I800='),1000,1214)[-1],'LONG')
        self.assertEqual(r.score(alignment('a','588=12D800='),1000,1214)[-1],'UNCERTAIN_END')

    def test_one_read_required(self):
        for rec in [alignment('a','1200=',start=930),alignment('b','1200=',start=40)]:
            self.assertEqual(r.score(rec,1000,1214)[-1],'WEAK_ARM')

    def test_mapping_quality(self):
        for q in (0,29,255):
            self.assertEqual(r.score(alignment('s',quality=q),1000,1000)[-1],'NONUNIQUE')
        self.assertEqual(r.score(dict(alignment('x'),primary='S'),1000,1000)[-1],'NONUNIQUE')
        self.assertEqual(r.score(alignment('s','500X900='),1000,1000)[-1],'LOW_ALIGNMENT')

    def test_ambiguous_columns(self):
        # Even when the PAF length omits ambiguous bases, require 70% overall.
        rec=dict(alignment('x','500X1000='),span=1000)
        self.assertEqual(r.score(rec,1000,1214)[-1],'LOW_ALIGNMENT')

    def test_invalid(self):
        for row in (dict(alignment('x'),matches=3),dict(alignment('x'),span=1401),dict(alignment('x'),cigar='1400M')):
            with self.assertRaises(ValueError):r.score(row,1000,1214)
        with self.assertRaises(ValueError):list(r.paf(['z']))
        with self.assertRaises(ValueError):r.read_group('q',{})
        self.assertEqual(r.read_group('m/123/12_45',None),'m/123')

    def test_collapse(self):
        a=[['k',str(i),str(g),'+',x,x+1500,60] for i,(g,x) in enumerate(
            [(1,100),(1,202),(2,220),(3,239),(4,260)])]
        self.assertEqual(len(r.collapse(a)),2)

    def test_command(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'sites.tsv').write_text('id\tcontig\tstart\tend\nx\tc\t1000\t1214\ny\tc\t3990\t3990\n')
            data=[alignment('m/1/0_100'),alignment('m/1/110_210',start=450),
                  alignment('m/2/ccs',start=500),alignment('m/3/ccs',strand='-',start=550)]
            (p/'map').write_text(''.join(map(line,data)))
            cmd=[sys.executable,'-B',r.__file__,'--paf',p/'map','--targets',p/'sites.tsv','--output',p/'out']
            subprocess.run(cmd,check=True,capture_output=True)
            a,b=r.table(p/'out/summary.tsv',r.SUMMARY)
            self.assertEqual((a['status'],a['independent'],b['status']),('SUPPORTED','3','NO_SUPPORT'))
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)
            data.append(alignment('missing','600=214D600='))
            r.run(p/'sites.tsv',data,p)
            self.assertEqual(next(r.table(p/'summary.tsv',r.SUMMARY))['status'],'DISCORDANT')


if __name__=='__main__':
    unittest.main()

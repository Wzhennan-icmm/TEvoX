import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import tevox_relic as relic


def allele(name, strand='+', ref='T', gap=70):
    q = [0, 60+gap]
    if strand == '-':
        q.reverse()
    return [relic.Hit(name, ref, 120+gap, strand, x, x+60, r, r+60, 39, 5)
            for x, r in zip(q, [35, 95])]


class TestRelic(unittest.TestCase):
    def setUp(self):
        self.a = {'T':allele('a')}
        self.b = {'T':allele('b','-')}

    def verdict(self, blocked=()):
        return relic.score_pair(self.a, self.b, blocked)

    def test_split_reverse(self):
        state, _, _, leads = self.verdict()
        self.assertEqual(state,'REVIEW')
        self.assertEqual(len(leads),1)
        bits, _, mode, a, b = leads[0]
        self.assertEqual((bits,mode,a.covered,b.qgap), (60,'SPLIT',120,70))
        self.assertEqual(b.describe()[3], '130-190,0-60')

    def test_order_and_spacing(self):
        self.b['T'] = allele('b','-',gap=150)
        self.assertEqual(self.verdict()[0], 'INSUFFICIENT')
        self.b['T'] = [h._replace(strand='+') for h in allele('b','-')]
        self.assertEqual(self.verdict()[0], 'INSUFFICIENT')

    def test_conflicting_strand_and_different_end(self):
        self.b['T'][0] = self.b['T'][0]._replace(strand='+')
        self.assertEqual(self.verdict()[0], 'INSUFFICIENT')
        self.b['T'] = [h._replace(rs=h.rs+50,re=h.re+50) for h in allele('b','-')]
        self.assertEqual(self.verdict()[0], 'INSUFFICIENT')

    def test_single_and_overlaps(self):
        self.a['T'] = [self.a['T'][0]._replace(length=100,bits=48)]
        self.b['T'] = [self.b['T'][0]._replace(qs=5,qe=65,length=100,bits=48)]
        self.assertEqual(self.verdict()[3][0][2],'SINGLE')
        h, k = allele('a')
        self.assertEqual(relic.path((h,k._replace(rs=90))).bits,50)
        self.assertIsNone(relic.path((h,k._replace(rs=86))))
        self.assertIsNone(relic.path((h,k._replace(rs=87))))

    def test_one_sided_exclusion(self):
        self.a['forbidden'] = [h._replace(entropy=0) for h in allele('a',ref='forbidden')]
        self.assertEqual(self.verdict()[0],'REVIEW')
        self.assertEqual(self.verdict({'forbidden'})[:2], ('EXCLUDED',['forbidden']))
        self.a['D.INE-1'] = allele('a',ref='D.INE-1')
        self.assertEqual(self.verdict()[0],'EXCLUDED')
        self.assertTrue(relic.VETO.search('foo.DNAREP1_DM'))
        self.assertTrue(relic.VETO.search('foo.TART_DV'))

    def test_duplicates_and_overflow(self):
        self.a['T'] *= 100
        self.assertEqual(self.verdict()[0],'REVIEW')
        self.a['T'] = [self.a['T'][0]._replace(rs=i,re=i+60) for i in range(65)]
        self.assertEqual(self.verdict()[0],'REPETITIVE')

    def test_input_validation(self):
        row = 'x\tT\t4\t1\t4\t13\t10\t48\t0\t100\t4\tACGT\tACGT\n'
        h = next(relic.parse_hits(io.StringIO(row)))
        self.assertEqual((h.qs,h.qe,h.rs,h.re,h.strand), (0,4,9,13,'-'))
        with self.assertRaises(ValueError):
            next(relic.parse_hits(io.StringIO(row.replace('48','NaN'))))
        with self.assertRaises(ValueError):
            next(relic.parse_hits(io.StringIO(row.replace('13','14'))))
        with self.assertRaises(ValueError):
            relic.read_pairs(io.StringIO('locus_id\tleft_id\tright_id\nL\ta\tb\nM\tb\tc\n'))

    def test_cli_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/'pairs').write_text('locus_id\tleft_id\tright_id\nL\ta\tb\nK\tx\ty\n')
            (d/'exclude').write_text('X\n')
            seq = 'GGACGCCAAGCTAGGTCAGCGAGCATACGTTACTTGAGATTGACATGTGAGC'
            n = len(seq)
            (d/'raw').write_text(''.join(
                f'{k}\tT\t{n}\t1\t{n}\t1\t{n}\t60\t0\t100\t{n}\t{seq}\t{seq}\n' for k in 'ab'))
            command = [sys.executable, '-B', str(ROOT/'scripts/tevox_relic.py'),
                       '--pairs', str(d/'pairs'), '--exclude-refs',str(d/'exclude')]
            for mode, path, folder in [('blast','raw','a'),('hsps','a/hsps.tsv','b')]:
                subprocess.run(command+['--'+mode,str(d/path),'--output',str(d/folder)],check=True)
            for table in ['pairs.tsv','leads.tsv','hsps.tsv']:
                self.assertEqual((d/'a'/table).read_text(), (d/'b'/table).read_text())
            self.assertIn('\tREVIEW\t',(d/'a/pairs.tsv').read_text())
            self.assertIn('\tINSUFFICIENT\t',(d/'a/pairs.tsv').read_text())


if __name__=='__main__':
    unittest.main()

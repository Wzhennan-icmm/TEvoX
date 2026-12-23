"""Regression tests for paired ancient-fragment homology and its vetoes."""
import csv
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0, str(SCRIPTS))
import tevox_ancient as ancient


class JointEvidence(unittest.TestCase):
    def test_coverage_complexity_score_and_reciprocal_overlap(self):
        x = ancient.Hit('+', 0, 80, 0, 80, 42, 4.2)
        for y, label in [
                (x._replace(rstart=32, rend=112), 'REVIEW'),
                (x._replace(rstart=33, rend=113), 'DISCORDANT'),
                (x._replace(rstart=40), 'DISCORDANT'),
                (x._replace(bits=41.99), 'WEAK'),
                (x._replace(qend=79), 'SHORT'),
                (x._replace(entropy=3.99), 'LOW_COMPLEXITY')]:
            self.assertEqual(ancient.verdict(x,y,(200,200),42), label)
        self.assertLess(ancient.entropy(b'ATAT'*50), 1.1)

    def test_no_cross_reference_pooling_or_pick_around_a_veto(self):
        x = ancient.Hit('+', 0, 80, 0, 80, 42, 4.2)
        data = {'a':b'A'*80, 'b':b'T'*80}
        hits = {'a':{'ref1':[x]}, 'b':{'ref2':[x]}}
        row, refs = ancient.classify('a','b',hits,data,40,set())
        self.assertEqual((row[0],refs), ('NO_SHARED_HIT',set()))
        hits['b']['ref1'] = [x]
        hits['a']['ref2'] = [x._replace(bits=41)]
        row, refs = ancient.classify('a','b',hits,data,40,{'ref2'})
        self.assertEqual((row[0],row[1],refs), ('EXCLUDED','ref2',{'ref1','ref2'}))

    def test_invalid_pairing_and_inputs(self):
        with TemporaryDirectory() as tmp:
            table = Path(tmp)/'pairs'
            for pairs in ('','x\ta\ta','x\ta\tb\nx\tc\td','x\ta\tb\ny\tb\tc'):
                table.write_text('\t'.join(ancient.HEADER)+'\n'+pairs)
                with self.assertRaises(ValueError):
                    ancient.read_pairs(table)
        for seq in [b'',b'AN',b'A'*2001]:
            with self.assertRaises(ValueError):
                ancient.scan({'r':b'A'}, {'a':seq}, '/missing')
        with self.assertRaises(ValueError):
            list(ancient.screen({'r':b'A'}, {}, {'x':('a','b')}, set(), '/missing'))
        with self.assertRaises(ValueError):
            list(ancient.screen({'r':b'A'}, {}, {'x':('a','b')}, {'bad'}, '/missing'))


@unittest.skipUnless(shutil.which('c++'), 'optional C++17 scanner')
class Scanner(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.scanner = cls.root/'tevox-ancient-scan'
        subprocess.run(['c++','-std=c++17',str(SCRIPTS/'tevox_ancient_scan.cpp'),
                        '-o',str(cls.scanner)], check=True)
        rng = random.Random(178)
        cls.ref = bytes(rng.choice(b'ACGT') for _ in range(600))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_spaced_seed_reverse_and_indel(self):
        original = self.ref[123:303]
        mutated = bytearray(original)
        for i in range(4,len(mutated),7):
            mutated[i] = ord('C') if mutated[i] == ord('A') else ord('A')
        self.assertFalse(any(original[i:i+7] == mutated[i:i+7] for i in range(len(original)-6)))
        reverse = mutated.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        reverse[80:80] = b'GAA'
        data = {'a':mutated,'b':reverse}
        row, refs = next(ancient.screen({'ref':self.ref},data,{'x':('a','b')},set(),self.scanner))
        r = dict(zip(ancient.COLUMNS,row))
        self.assertEqual(refs, {'ref'})
        self.assertEqual((r['left_strand'],r['right_strand'],r['status']), ('+','-','REVIEW'))
        self.assertEqual((r['right_qstart'],r['right_qend']), (1,len(reverse)))
        self.assertEqual((r['right_rstart'],r['right_rend']), (123,302))

    def test_exhaustive_recovers_without_a_seed(self):
        # All possible windows of the spaced word have a substituted base.
        altered = bytearray(self.ref[:180])
        for i in range(1,len(altered),4):
            altered[i] = ord('A') if altered[i] != ord('A') else ord('G')
        data = {'a':altered, 'b':altered}
        refs = {'ref':self.ref[:180]}
        args = (refs,data,{'x':('a','b')},set(),self.scanner)
        row, _ = next(ancient.screen(*args, exhaustive=True))
        self.assertEqual(row[3], 'REVIEW')
        raw = ancient.scan(refs, {'short':self.ref[:10]}, self.scanner)
        self.assertFalse(raw['short'])
        raw = ancient.scan(refs, {'short':self.ref[:10]}, self.scanner, exhaustive=True)
        self.assertTrue(raw['short'])

    def test_command_discordant_domains(self):
        queries = self.root/'queries.fa'
        library = self.root/'library.fa'
        pairs = self.root/'pairs.tsv'
        output = self.root/'screen.tsv'
        queries.write_bytes(b'>a\n'+self.ref[:150]+b'\n>b\n'+self.ref[-150:]+b'\n')
        library.write_bytes(b'>ref\n'+self.ref+b'\n')
        pairs.write_text('locus_id\tleft_id\tright_id\nx\ta\tb\n')
        cmd = [sys.executable, str(SCRIPTS/'tevox_ancient.py'), '--queries',str(queries),
               '--library',str(library),'--pairs',str(pairs),'--scanner',str(self.scanner),
               '--output',str(output)]
        subprocess.run(cmd, check=True)
        with output.open() as stream:
            row, = csv.DictReader(stream, delimiter='\t')
        self.assertEqual(row['status'], 'DISCORDANT')
        self.assertEqual(row['n_passing'], '0')
        self.assertNotEqual(subprocess.run(cmd, stderr=subprocess.PIPE).returncode, 0)


if __name__ == '__main__':
    unittest.main()

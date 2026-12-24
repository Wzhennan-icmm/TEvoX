"""Regression checks for exact assembly-component handling and BED projection."""
import csv
import gzip
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import tevox_alias as alias


def sequence(seed):
    return ''.join(random.Random(seed).choices('ACGT', k=10000)).encode()


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


class Components(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.seq = sequence(123)
        self.alt = sequence(456)
        self.breaks = b'N'*100
        self.primary = self.root/'p'
        self.primary.write_text('chr\n')

    def run_cli(self, *args, fail=False):
        cmd = [sys.executable, '-B', ROOT/'scripts/tevox_alias.py', *args]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if fail:
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn('Traceback', result.stderr)
        else:
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_orientation_digest_replay_and_bed(self):
        other = alias.reverse(self.alt)
        chrom = self.seq+self.breaks+other
        f = self.root/'src.fa.gz'
        with gzip.open(f, 'wb') as handle:
            handle.write(b'>a name\n'+self.seq.lower()+b'\n>b\n'+self.alt+
                         b'\n>chr name\n'+chrom+b'\n>rest\nACTC\n')
        before = f.read_bytes()
        intervals = self.root/'q'
        intervals.write_text('# header\na\t0\t1\tL\t0\t+\nb\t2\t10\tR\t0\t-\n'
                             'b\t0\t0\tcut\t0\t+\nb\t10000\t10000\nchr\t0\t1\nrest\t2\t4\n')
        out = self.root/'out'
        self.run_cli('--fasta', f, '--chromosomes', self.primary, '--output', out,
                     '--emit-fasta', '--intervals', intervals)
        self.assertEqual(before, f.read_bytes())
        self.assertEqual(dict(alias.fasta_records(out/'assembly.fa.gz')),
                         {'chr': chrom, 'rest': b'ACTC'})
        self.assertEqual((out/'intervals.bed').read_text(),
                         '# header\nchr\t0\t1\tL\t0\t+\nchr\t20090\t20098\tR\t0\t+\n'
                         'chr\t20100\t20100\tcut\t0\t-\nchr\t10100\t10100\nchr\t0\t1\nrest\t2\t4\n')
        self.assertEqual([r['strand'] for r in rows(out/'aliases.tsv')], ['+', '-'])
        replay = self.root/'replay'
        self.run_cli('--replay', out, '--intervals', intervals, '--output', replay)
        self.assertFalse((replay/'assembly.fa.gz').exists())
        for path in replay.iterdir():
            self.assertEqual(path.read_bytes(), (out/path.name).read_bytes())
        self.run_cli('--replay', out, '--emit-fasta', '--output', self.root/'bad', fail=True)
        self.run_cli('--replay', out, '--output', replay, fail=True)
        intervals.write_text('missing\t0\t3\n')
        error = self.root/'rejected'
        self.run_cli('--replay', out, '--intervals', intervals, '--output', error, fail=True)
        self.assertFalse(error.exists())

    def decisions(self, chrom, **extra):
        records, matches = alias.candidates({'chr':chrom, **extra}, {'chr'})
        with TemporaryDirectory() as d:
            alias.decide(records, matches, Path(d))
            return {r['contig']: r['decision'] for r in rows(Path(d)/'audit.tsv')}

    def test_internal_ambiguity_literal(self):
        s = self.seq[:240] + b'RMKSWBDHVYN' + self.seq[251:]
        chrom = self.alt + self.breaks + s
        rc = (self.seq[:240] + b'RMKSWBDHVYN' + self.seq[251:]).translate(
            bytes.maketrans(b'ACGTRMKSWBDHVYN', b'TGCAYKMSWVHDBRN'))[::-1]
        self.assertEqual(self.decisions(chrom, exact=rc, changed=s.replace(b'N', b'A')),
                         {'chr':'PRIMARY', 'exact':'ALIAS', 'changed':'NO_COMPONENT'})

    def test_exact_placements_on_distinct_primaries(self):
        seq = self.seq
        records, matches = alias.candidates({'A':seq+self.breaks+self.alt,
                                             'B':b'T'+alias.reverse(seq)+b'C', 'query':seq},
                                            {'A', 'B'})
        self.assertEqual(records[-1].exact_cap2, 2)
        self.assertEqual(len(matches), 1)
        self.assertEqual(alias.decide(records, matches, self.root), {})

    def test_duplicate_sources_and_nested_claims(self):
        s, t, g = self.seq, self.alt, self.breaks
        self.assertEqual(self.decisions(s+g+t, a=s, b=alias.reverse(s), c=s+g+t+g),
                         {'chr':'PRIMARY','a':'OVERLAP','b':'OVERLAP','c':'AMBIGUOUS_BASES'})
        test = self.decisions(s+g+t+g+sequence(789), a=s, b=s+g+t, c=t)
        self.assertEqual([test[n] for n in 'abc'], ['OVERLAP']*3)

    def test_repeat_copy_and_palindrome(self):
        s = self.seq
        pal = s[:5000]+alias.reverse(s[:5000])
        chrom = self.breaks.join([s, alias.reverse(s), pal])
        test = self.decisions(chrom, a=s, b=pal)
        self.assertEqual(test['a'], 'MULTIPLE')
        self.assertEqual(test['b'], 'MULTIPLE')

    def test_reject_one_sided_short_and_uncertain(self):
        s, t = self.seq, self.alt
        chrom = s+self.breaks[:-1]+t
        test = self.decisions(chrom, a=s, b=t, c=s[:-1], d=b'N'+s[1:],
                              e=s[:4000]+b'N'*501+s[4501:], f=chrom)
        self.assertEqual(test, dict(chr='PRIMARY', a='NO_COMPONENT', b='NO_COMPONENT',
                                    c='SHORT', d='AMBIGUOUS_BASES', e='AMBIGUOUS_BASES',
                                    f='NO_COMPONENT'))

    def test_reject_periodic(self):
        seq = b'ACGTA'*2000
        test = self.decisions(seq+self.breaks+self.alt, a=seq)
        self.assertEqual(test['a'], 'LOW_COMPLEXITY')

    def test_invalid_names_and_bases(self):
        for text in ['chr\nchr', 'chr name', '', '# chr']:
            self.primary.write_text(text)
            with self.assertRaises(ValueError):
                alias.primary_ids(self.primary)
        for text in ['>chr\n>other\nACGT', '>chr\nACGT\n>chr\nACGT', '>chr\nAC.GT', '>X\nACGT']:
            self.primary.write_text(text)
            with self.assertRaises(ValueError):
                alias.load(self.primary, {'chr'})

    def test_stale_projection_and_untrusted_records(self):
        records, matches = alias.candidates({'chr':self.seq+self.breaks+self.alt,
                                              's':self.seq}, {'chr'})
        alias.decide(records, matches, self.root)
        for change in (dict(chromosome='s'), dict(right_N=99), dict(start=1),
                       dict(strand='.'), dict(contig='bad')):
            with TemporaryDirectory() as d:
                p = Path(d)
                alias.table(p/'records.tsv', alias.Record._fields, records)
                alias.table(p/'matches.tsv', alias.Match._fields, [matches[0]._replace(**change)])
                with self.assertRaises(ValueError):
                    alias.replay(p)
        for bed in ['q\t1\t5', 's\t-1\t0', 's\t0\t10001', 's\t1\t3\tn\t0\t+\t0']:
            self.primary.write_text(bed+'\n')
            with TemporaryDirectory() as d, self.assertRaises(ValueError):
                alias.project(self.primary, records, {}, Path(d))


if __name__ == '__main__':
    unittest.main()

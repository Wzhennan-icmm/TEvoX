"""Public CLI checks for the opt-in v2 junction and unannotated-body gates."""
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


BIN = Path(os.environ.get('TEVOX_BIN', Path(__file__).parents[1] / 'tevox')).resolve()
FLAG = '--strict-junctions'
EMPTY = 'EMPTY_SITE_CONFIRMED'
UNANNOTATED = 'PRESENT_UNANNOTATED'


class StrictJunctionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.serial = 0

    def call(self, body, *options, left='100=', right='130=', strand='+',
             reverse_view=False, gap=False, reject=False):
        """Construct one TE in A. Operations below are in A-forward order."""
        def operations(text):
            return [(int(n), op) for n, op in re.findall(r'(\d+)([=XID])', text)]

        self.serial += 1
        prefix = 'run%d' % self.serial
        ops = operations(left + body + right)
        n = sum(size for size, op in operations(body) if op != 'D')
        a = 'A' * (100 + n + 130)
        b = ''.join(('A' if op == '=' else 'C') * k for k, op in ops if op != 'I')
        if gap:
            b = b[:99] + 'N' + b[100:]
        if strand == '-':
            b = b.translate(str.maketrans('AC', 'TG'))[::-1]
        (self.root / 'A.fa').write_text(f'>a\n{a}\n')
        (self.root / 'B.fa').write_text(f'>b\n{b}\n>other\n' + 'C' * 300 + '\n')
        (self.root / 'A.bed').write_text(f'a\t100\t{100+n}\tsource\t0\t+\tF\tDNA\n')
        (self.root / 'B.bed').write_text('other\t100\t150\tunused\t0\t+\tF\tDNA\n')
        query, target = ('a', len(a)), ('b', len(b))
        if reverse_view:
            # B -> A stores the target A-forward path with I and D exchanged.
            query, target = target, query
            ops = [(k, {'I': 'D', 'D': 'I'}.get(op, op)) for k, op in ops]
        elif strand == '-':
            ops.reverse()
        cigar = ''.join(f'{k}{op}' for k, op in ops)
        matched = sum(k for k, op in ops if op == '=')
        block = sum(k for k, op in ops)
        (self.root / 'pair.paf').write_text(
            f'{query[0]}\t{query[1]}\t0\t{query[1]}\t{strand}\t'
            f'{target[0]}\t{target[1]}\t0\t{target[1]}\t{matched}\t{block}\t60\tcg:Z:{cigar}\n')
        if reverse_view:
            (self.root / 'genomes.tsv').write_text('A\tA.fa\tA.bed\nB\tB.fa\tB.bed\n')
            (self.root / 'alignments.tsv').write_text('B\tA\tpaf\tpair.paf\n')
            args = ['graph', '--manifest', 'genomes.tsv', '--alignments', 'alignments.tsv']
        else:
            args = ['pair', '--genome-a', 'A', '--fasta-a', 'A.fa', '--te-a', 'A.bed',
                    '--genome-b', 'B', '--fasta-b', 'B.fa', '--te-b', 'B.bed', '--paf', 'pair.paf']
        proc = subprocess.run([BIN, *args, *options, '--output', prefix],
                              text=True, capture_output=True, cwd=self.root)
        marker = self.root / (prefix + '.run.json')
        if reject:
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn('--strict-junctions requires --inference v2', proc.stderr)
            self.assertFalse(marker.exists())
            return
        self.assertEqual(proc.returncode, 0, proc.stderr)
        config = json.loads(marker.read_text())['config']
        self.assertEqual(config['inference'], 'v2')
        self.assertIs(config['strict_junctions'], FLAG in options)
        with (self.root / (prefix + '.states.tsv')).open() as stream:
            states = list(csv.DictReader(stream, delimiter='\t'))
        source, = [r for r in states if r['genome_id'] == 'A' and r['member_ids'] == 'source']
        result, = [r for r in states if r['genome_id'] == 'B' and r['locus_id'] == source['locus_id']]
        with (self.root / (prefix + '.decisions.tsv')).open() as stream:
            decision, = [r for r in csv.DictReader(stream, delimiter='\t')
                         if r['source_te_id'] == 'source']
        self.assertEqual(result['claimable'], decision['claimable'])
        self.assertEqual(result['state'], decision['legacy_state'])
        return result

    def check_veto(self, body, baseline, reason, **kwargs):
        self.assertEqual(self.call(body, **kwargs)['state'], baseline)
        strict = self.call(body, FLAG, **kwargs)
        self.assertEqual(strict['claimable'], 'false')
        self.assertEqual(strict['biological_state'], 'UNKNOWN')
        self.assertEqual(strict['evidence'], reason)

    def test_clean_empty_and_reverse_projection(self):
        for strand, coordinate in [('+', '100'), ('-', '130')]:
            for view in (True, False):
                with self.subTest(strand=strand, reverse_view=view):
                    s = self.call('20I30I', FLAG, strand=strand, reverse_view=view)
                    self.assertEqual((s['state'], s['claimable']), (EMPTY, 'true'))
                    self.assertEqual((s['start'], s['end']), (coordinate, coordinate))
                    self.check_veto('40I10=', EMPTY, 'STRICT_JUNCTION_RESIDUE',
                                    strand=strand, reverse_view=view)

    def test_retained_residue_and_contiguity(self):
        # 5/50 and 20/300 pass both cutoffs. The next base fails one of them.
        for body in ('45I5=', '280I20=', '50I5D', '5D50I'):
            with self.subTest(body=body):
                self.assertEqual(self.call(body, FLAG)['state'], EMPTY)
        for body in ('44I6=', '279I21=', '6D50I', '50I6D', '40I1=9I'):
            with self.subTest(body=body):
                self.check_veto(body, EMPTY, 'STRICT_JUNCTION_RESIDUE')

    def test_individual_flanks_and_junction_n(self):
        s = self.call('50I', FLAG, left='40X60=', right='60=40X30=')
        self.assertEqual(s['state'], EMPTY)
        for kwargs in ({'left': '41X59='}, {'right': '59=41X30='},
                       {'left': '99=1X', 'gap': True}):
            with self.subTest(kwargs=kwargs):
                self.check_veto('50I', EMPTY, 'STRICT_JUNCTION_FLANK', **kwargs)

    def test_partial_or_replaced_body(self):
        for body in ('33=17X', '40=10I', '25=15D25='):
            with self.subTest(body=body):
                self.assertEqual(self.call(body, FLAG)['state'], UNANNOTATED)
        for body in ('32=18X', '30=10X10I', '39=11I', '25=16D25='):
            for strand in '+-':
                with self.subTest(body=body, strand=strand):
                    self.check_veto(body, UNANNOTATED, 'STRICT_TE_BODY_CONFLICT', strand=strand)

    def test_default_v2_reproducible_and_legacy_incompatible(self):
        default = self.call('40I10=')
        self.assertEqual(default['state'], EMPTY)
        self.assertEqual(self.call('40I10=', '--inference', 'v2'), default)
        self.call('50I', FLAG, '--inference', 'legacy', reject=True)
        self.call('50I', '--inference', 'legacy', FLAG, reverse_view=True, reject=True)


if __name__ == '__main__':
    unittest.main()

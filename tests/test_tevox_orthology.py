"""End-to-end checks of chain inference and conservative graph extension."""
import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from tevox_chains import ChainMap
from tevox_orthology import edit_distance


def distance_dp(a, b):
    row = list(range(len(b)+1))
    for i, x in enumerate(a):
        old, row = row, [i+1]
        for j, y in enumerate(b):
            row.append(min(old[j]+(x != y), old[j+1]+1, row[-1]+1))
    return row[-1]


class EditDistance(unittest.TestCase):
    def test_against_global_dynamic_programming(self):
        rng = random.Random(7821)
        for n in [0, 1, 31, 63, 64, 65, 127, 128, 129, 256] + [rng.randrange(140) for _ in range(40)]:
            a = bytes(rng.choices(b'ACGT', k=n))
            for b in (bytes(rng.choices(b'ACGT', k=rng.randrange(170))), a[:n//2]+b'TCA'+a[n//2+1:]):
                expected = distance_dp(a, b)
                self.assertEqual(edit_distance(a, b), expected)
                self.assertEqual(edit_distance(bytearray(b), bytearray(a)), expected)
            self.assertEqual(edit_distance(a, a), 0)


HEADER = ('locus_id genome_id state copy_count member_ids contig start end technical_state '
          'biological_state annotation_state claim_type claimable claimability_reason schema_version').split()
LEFT, RIGHT = 'CTGA'*45, 'AACG'*40
BODY = 'GACCTT'*20
PRESENT = 'PRESENT_ANNOTATED'
PROJECTED = 'PRESENT_UNANNOTATED'
EMPTY = 'EMPTY_SITE_CONFIRMED'
UNKNOWN = 'UNCALLABLE'


def read_table(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def native_pair(locus='old', name='a', reason='NO_SPANNING_ALIGNMENT'):
    return [[locus, 'A', PRESENT, '1', name, 'src', '180', '300', 'CALLABLE', 'PRESENT',
             'MATCHED', 'PRESENCE', 'true', 'DIRECT_ANNOTATION_PRESENT', '1.3.0'],
            [locus, 'B', UNKNOWN, '0', '.', '.', '.', '.', 'UNCALLABLE', 'UNKNOWN',
             'UNKNOWN', 'NONE', 'false', reason, '1.3.0']]


class OrthologyCLI(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/'genomes.tsv').write_text(
            'genome_id\tfasta\tte_annotation\nA\tA.fa\tA.bed\nB\tB.fa\tB.bed\n')
        (self.root/'chains.tsv').write_text('genome_id\tpath\nA\tA.chain\nB\tB.chain.gz\n')
        self.run_no = 0

    def fixture(self, body='', annotated=False, duplicate=False, split=None, ambiguous=False,
                gap=False, source_gap=False):
        # The common reference is empty at 180. B is reverse-complemented,
        # placing the true breakpoint at 160 on its forward contig.
        src = LEFT + BODY + RIGHT
        if source_gap:
            src = src[:179] + 'N' + src[180:]
        (self.root/'A.fa').write_text('>src\n'+src+'\n')
        bed = 'src\t180\t300\ta\t0\t+\tFam\tDNA\n'
        if duplicate:
            bed += 'src\t180\t300\ta2\t0\t+\tFam\tDNA\n'
        (self.root/'A.bed').write_text(bed)
        dest = (LEFT[:-1]+'N' if gap else LEFT) + body + RIGHT
        rev = dest.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        fasta = '>dst\n'+rev+'\n'
        if ambiguous:
            fasta += '>dup\n'+rev+'\n'
        (self.root/'B.fa').write_text(fasta)
        (self.root/'B.bed').write_text('dst\t160\t280\tb\t0\t-\tFam\tDNA\n' if annotated else '')
        source = 'chain 900 ref 340 + 0 340 src 460 + 0 460 7\n180 0 120\n160\n\n'
        if split == 'A':
            source = ('chain 400 ref 340 + 0 180 src 460 + 0 180 7\n180\n\n'
                      'chain 500 ref 340 + 180 340 src 460 + 300 460 7\n160\n\n')
        (self.root/'A.chain').write_text(source)
        n = len(dest)
        blocks = f'180 0 {len(body)}\n160' if body else '340'
        target = f'chain 900 ref 340 + 0 340 dst {n} - 0 {n} 9\n{blocks}\n\n'
        if split == 'B':
            target = ('chain 400 ref 340 + 0 180 dst 340 - 0 180 9\n180\n\n'
                      'chain 500 ref 340 + 180 340 dst 340 - 180 340 9\n160\n\n')
        if ambiguous:
            target += target.replace('dst', 'dup').replace('900', '300')
        with gzip.open(self.root/'B.chain.gz', 'wt') as f:
            f.write(target)

    def cli(self, native=None, expect_error=False):
        self.run_no += 1
        out = self.root / f'out{self.run_no}'
        cmd = [sys.executable, '-B', ROOT/'scripts/tevox_orthology.py', '--manifest', 'genomes.tsv',
               '--chains', 'chains.tsv', '--output', out]
        if native is not None:
            path = self.root/'native.states.tsv.gz'
            with gzip.open(path, 'wt', newline='') as f:
                csv.writer(f, delimiter='\t', lineterminator='\n').writerows([HEADER, *native])
            cmd += ['--states', path]
        res = subprocess.run(cmd, cwd=self.root, capture_output=True, text=True)
        if expect_error:
            self.assertNotEqual(res.returncode, 0)
            self.assertFalse((out/'run.json').exists())
            self.assertFalse((out/'states.tsv.gz').exists())
            self.assertNotIn('Traceback', res.stderr)
            return
        self.assertEqual(res.returncode, 0, res.stderr)
        report = json.loads((out/'run.json').read_text())
        self.assertEqual(report['mode'], 'extend' if native is not None else 'chains')
        self.out = out
        self.report = report
        return read_table(out/'states.tsv.gz')

    def test_reciprocal_link(self):
        self.fixture(BODY, annotated=True)
        rows = self.cli()
        self.assertEqual(self.report['graph']['linked_loci'], 1)
        self.assertEqual(len({r['locus_id'] for r in rows}), 1)
        self.assertEqual([(r['genome_id'], r['state'], r['member_ids']) for r in rows],
                         [('A', PRESENT, 'a'), ('B', PRESENT, 'b')])
        probes = read_table(self.out/'probes.tsv.gz')
        self.assertEqual({(r['member'], r['target_member'], r['strand']) for r in probes},
                         {('a', 'b', '-'), ('b', 'a', '-')})

    def test_standalone_and_extension(self):
        for body, state, end in [('', EMPTY, '160'), (BODY, PROJECTED, '280')]:
            with self.subTest(state=state):
                self.fixture(body)
                direct = self.cli()
                old = native_pair()
                extended = self.cli(old)
                self.assertEqual(extended[0], dict(zip(HEADER, old[0])))
                self.assertEqual(extended[1], dict(direct[1], locus_id='old'))
                b = extended[1]
                self.assertEqual((b['state'], b['claimable'], b['claimability_reason']),
                                 (state, 'true', 'BILATERAL_CHAIN'))
                self.assertEqual((b['contig'], b['start'], b['end']), ('dst', '160', end))
                self.assertEqual(read_table(self.out/'changes.tsv'), [
                    {key: b[key] for key in ('locus_id', 'genome_id', 'state', 'contig', 'start', 'end')}])

    def test_gap_ambiguity_and_unrelated_body(self):
        for opts, reason in [({'gap': True}, 'TARGET_GAP'), ({'body': 'N'*120}, 'TARGET_GAP'),
                             ({'source_gap': True}, 'SOURCE_GAP'),
                             ({'ambiguous': True}, 'NO_TARGET_ANCHOR'),
                             ({'body': 'A'*120}, 'BODY_MISMATCH')]:
            with self.subTest(reason=reason):
                self.fixture(**opts)
                b = self.cli()[1]
                self.assertEqual((b['state'], b['claimable']), (UNKNOWN, 'false'))
                stats = self.report['sources' if reason == 'SOURCE_GAP' else 'projections']
                self.assertEqual(stats[reason], 1)
                self.assertFalse(read_table(self.out/'probes.tsv.gz'))

    def test_reused_numeric_ids_cannot_bridge_separate_records(self):
        for db, target, label, stat in [('A', 'A.chain', 7, 'SOURCE_CHAIN_BREAK'),
                                        ('B', 'B.chain.gz', 9, 'TARGET_CHAIN_BREAK')]:
            with self.subTest(split=db):
                self.fixture(split=db)
                raw = ChainMap(self.root/target).from_ref('ref', 0, 340)
                unique = ChainMap(self.root/target, distinct_records=True).from_ref('ref', 0, 340)
                self.assertEqual([b.chain for b in raw], [label, label])
                self.assertEqual(len({b.chain for b in unique}), 2)
                self.assertEqual(self.cli()[1]['state'], UNKNOWN)
                self.assertEqual(self.report['sources' if db == 'A' else 'projections'][stat], 1)

    def test_collisions_in_new_and_reserved_cells(self):
        self.fixture(duplicate=True)
        direct = self.cli()
        self.assertEqual([r['claimability_reason'] for r in direct if r['genome_id'] == 'B'],
                         ['COLLIDING_LOCI', 'COLLIDING_LOCI'])
        native = native_pair() + native_pair('second', 'a2')
        for reserve in (False, True):
            if reserve:
                native[1] = ['old', 'B', EMPTY, '0', '.', 'dst', '160', '160', 'CALLABLE', 'EMPTY',
                             'NOT_APPLICABLE', 'EMPTY_SITE', 'true', 'EXISTING_CALL', '1.3.0']
            rows = self.cli(native)
            self.assertEqual(rows, [dict(zip(HEADER, r)) for r in native])
            self.assertEqual(self.report['graph']['COLLIDING_LOCI'], 1 if reserve else 2)
            self.assertFalse(read_table(self.out/'changes.tsv'))

    def test_preserve_blocked_and_multicopy_graph_members(self):
        self.fixture()
        native = native_pair(reason='PROJECTION_AMBIGUOUS')
        self.assertEqual(self.cli(native), [dict(zip(HEADER, r)) for r in native])
        self.fixture(duplicate=True)
        native = native_pair()
        native[0][3:8] = ['2', 'a,a2', 'src,src', '180,180', '300,300']
        self.assertEqual(self.cli(native), [dict(zip(HEADER, r)) for r in native])
        self.assertFalse(read_table(self.out/'changes.tsv'))

    def test_reject_unknown_incomplete_or_inconsistent_membership(self):
        self.fixture()
        for index, bad in ((3, '2'), (4, 'absent'), (5, 'other'), (6, '181'), (7, '299')):
            with self.subTest(field=HEADER[index]):
                native = native_pair()
                native[0][index] = bad
                self.cli(native, expect_error=True)
        self.cli(native_pair() + native_pair('second'), expect_error=True)
        self.fixture(duplicate=True)
        self.cli(native_pair(), expect_error=True)


if __name__ == '__main__':
    unittest.main()

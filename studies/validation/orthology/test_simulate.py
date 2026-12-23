"""Independent consistency checks for the frozen development assemblies."""
from collections import Counter, defaultdict
import csv
import gzip
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import simulate


def read_fasta(path):
    records = {}
    for raw in path.read_text().split('>')[1:]:
        name, *seq = raw.splitlines()
        if name in records:
            raise ValueError('duplicate contig')
        records[name] = ''.join(seq)
    return records


def rev(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def mismatches(s, t):
    if len(s) != len(t):
        raise ValueError('unequal homolog lengths')
    return sum(a != b for a, b in zip(s, t))


def decode_chains(path, common, sample):
    """Expand the blocks independently in strand-relative query coordinates."""
    links = defaultdict(list)
    ids = set()
    with gzip.open(path, 'rt') as f:
        for record in f.read().strip().split('\n\n'):
            head, *rows = record.splitlines()
            tag, _, t, nt, ts, lo, hi, q, nq, strand, start, end, uid = head.split()
            if (tag != 'chain' or ts != '+' or strand not in ('+', '-') or uid in ids
                    or int(nt) != len(common[t]) or int(nq) != len(sample[q])):
                raise ValueError('malformed chain header')
            ids.add(uid)
            x, y = int(lo), int(start)
            target = sample[q] if strand == '+' else rev(sample[q])
            positions = {}
            for idx, line in enumerate(rows):
                length, *gaps = map(int, line.split())
                if length < 1 or len(gaps) != (0 if idx == len(rows)-1 else 2):
                    raise ValueError('malformed block')
                if gaps and (min(gaps) < 0 or sum(gaps) == 0):
                    raise ValueError('bad chain gap')
                if mismatches(common[t][x:x+length], target[y:y+length]) > length * .4:
                    raise ValueError('chain inconsistent with underlying bases')
                positions.update(zip(range(x, x+length), range(y, y+length)))
                x += length + (gaps[0] if gaps else 0)
                y += length + (gaps[1] if gaps else 0)
            if (x, y) != (int(hi), int(end)) or x > int(nt) or y > int(nq):
                raise ValueError('inconsistent terminal coordinates')
            links[t].append((q, strand, positions))
    return links


class SimulatedChains(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.folder = Path(tmp.name) / 'dev'
        cls.manifest = simulate.generate('dev', cls.folder)
        # Validate against the actual independent scoring schema.
        path = Path(__file__).resolve().parents[1] / 'distant' / 'score.py'
        spec = importlib.util.spec_from_file_location('distant_score', path)
        scorer = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(scorer)
        cls.truth = scorer.ground_truth(cls.folder / 'truth.tsv')
        cls.fa = {s: read_fasta(cls.folder / (s+'.fa')) for s in ('A', 'B', 'common')}
        cls.links, cls.bed = {}, {}
        with (cls.folder / 'chains.tsv').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                db = row['genome_id']
                cls.links[db] = decode_chains(cls.folder / row['path'], cls.fa['common'], cls.fa[db])
                with (cls.folder / (db+'.bed')).open() as bed:
                    cls.bed[db] = list(csv.reader(bed, delimiter='\t'))

    def test_design_and_annotations(self):
        self.assertEqual(self.manifest['content_sha256'], simulate.CONTENT_LOCKS['dev'])
        self.assertNotEqual(*simulate.LOCKS.values())
        self.assertEqual(len(self.truth), 168)
        self.assertEqual(Counter(r['expected'] for r in self.truth.values()),
                         {'PRESENT_ANNOTATED': 24, 'EMPTY_SITE_CONFIRMED': 24,
                          'PRESENT_UNANNOTATED': 24, 'UNKNOWN': 96})
        for db in ('A', 'B'):
            ids = set()
            for name, a, b, uid, _, strand, _, category in self.bed[db]:
                self.assertNotIn(uid, ids)
                ids.add(uid)
                self.assertTrue(0 <= int(a) < int(b) <= len(self.fa[db][name]))
                self.assertGreaterEqual(int(b)-int(a), 100)
                self.assertIn(strand, ('+', '-'))
                self.assertEqual(category, 'DNA')
                if db == 'A':
                    row = self.truth[uid]
                    self.assertEqual((name, a, b), (row['a_contig'], row['a_start'], row['a_end']))
            if db == 'A':
                self.assertEqual(ids, set(self.truth))

    def test_two_sided_anchors_and_special_chains(self):
        orientations = set()
        for row in self.truth.values():
            ctg = row['common_contig']
            c, d = int(row['common_start']), int(row['common_end'])
            strands = []
            for db in ('A', 'B'):
                links = self.links[db][ctg]
                special = row['case'] if db == 'B' else ''
                self.assertEqual(len(links), {'nonhomologous': 0, 'ambiguous': 2}.get(special, 1))
                if special == 'ambiguous':
                    self.assertNotEqual(links[0][0], links[1][0])
                    self.assertEqual(links[0][1:], links[1][1:])
                if not links:
                    continue
                q, strand, positions = links[0]
                if special == 'one_sided':
                    self.assertIn(c-20, positions)
                    self.assertNotIn(d+20, positions)
                    continue
                if special == 'ambiguous':
                    continue
                key = db.lower()
                self.assertEqual(q, row[key+'_contig'])
                a, b = int(row[key+'_start']), int(row[key+'_end'])
                if strand == '-':
                    a, b = len(self.fa[db][q])-b, len(self.fa[db][q])-a
                strands.append(strand)
                for offset in (9, 20, 100, 155):
                    self.assertEqual(positions[c-offset], a-offset)
                    self.assertEqual(positions[d+offset], b+offset)
            if len(strands) == 2:
                orientations.add(tuple(strands))
                self.assertEqual(row['strand'], '+' if strands[0] == strands[1] else '-')
        self.assertEqual(orientations, {('+', '+'), ('-', '+'), ('+', '-'), ('-', '-')})

    def test_independent_sequences_and_bed_targets(self):
        lengths, occupancy = set(), Counter()
        for row in self.truth.values():
            a, b = int(row['a_start']), int(row['a_end'])
            n = b-a
            lengths.add(n)
            common = int(row['common_end'])-int(row['common_start'])
            self.assertIn(common, (0, n))
            occupancy[row['case'], common > 0] += 1
            if row['b_contig'] == '.':
                self.assertIn(row['case'], ('one_sided', 'nonhomologous', 'ambiguous'))
                continue
            u, v = int(row['b_start']), int(row['b_end'])
            source = self.fa['A'][row['a_contig']][a-700:b+700]
            dest = self.fa['B'][row['b_contig']][u-700:v+700]
            if row['strand'] == '-':
                dest = rev(dest)
            rate = int(row['divergence'])
            for left, right in ((source[:700], dest[:700]), (source[-700:], dest[-700:])):
                self.assertEqual(mismatches(left, right), 7*rate)
            body = dest[700:-700]
            annotations = [r for r in self.bed['B'] if r[0] == row['b_contig']
                           and int(r[1]) < v and int(r[2]) > u]
            if row['expected'].startswith('PRESENT_'):
                self.assertEqual(mismatches(source[700:-700], body), (n*rate+50)//100)
                if row['expected'] == 'PRESENT_ANNOTATED':
                    self.assertEqual([r[3] for r in annotations], [row['b_id']])
                    self.assertEqual(annotations[0][1:3], [str(u), str(v)])
                else:
                    self.assertFalse(annotations)
            elif row['expected'] == 'EMPTY_SITE_CONFIRMED':
                self.assertEqual(body, '')
                self.assertNotIn('N', dest)
                self.assertFalse(annotations)
            elif row['case'] == 'gap':
                self.assertEqual(body, 'N'*n)
            elif row['case'] == 'replacement':
                self.assertGreater(mismatches(body, source[700:-700]), n*.50)
            elif row['case'] == 'fragment':
                self.assertLessEqual(len(body), n//3)
            elif row['case'] in ('tandem', 'family_shift'):
                self.assertEqual(len(annotations), 2 if row['case'] == 'tandem' else 1)
                self.assertTrue(all(r[6] == row['family'] for r in annotations))
                self.assertGreater(len(body), n)
        self.assertEqual(lengths, set(simulate.LENGTHS))
        self.assertEqual(occupancy, {(c, state): 6 for c in simulate.CASES for state in (False, True)})

    def test_triplicated_core(self):
        groups = defaultdict(list)
        for row in self.truth.values():
            if row['case'].startswith('repeat_'):
                a, b = int(row['a_start']), int(row['a_end'])
                seq = self.fa['A'][row['a_contig']][a-700:b+700]
                groups[min(seq, rev(seq))].append(row)
        self.assertEqual(len(groups), 12)
        for rows in groups.values():
            self.assertEqual({r['case'] for r in rows}, set(simulate.REPEATS))
            for name in ('a_contig', 'b_contig', 'common_contig'):
                self.assertEqual(len({r[name] for r in rows}), 3)


if __name__ == '__main__':
    unittest.main()

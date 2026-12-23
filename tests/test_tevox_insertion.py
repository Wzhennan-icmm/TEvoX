"""Independent tests of directed insertion characters and unrooted consensus."""
from collections import Counter
import csv
from itertools import permutations, product
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from tevox_compatibility import infer_insertion


TOTAL = {4: 15, 5: 105, 6: 945, 7: 10395}


def graft(node, tip):
    """Attach the new leaf above the root or on any existing edge."""
    yield node, tip
    if isinstance(node, tuple):
        left, right = node
        for branch in graft(left, tip):
            yield branch, right
        for branch in graft(right, tip):
            yield left, branch


def rooted(taxa):
    trees = [(taxa[0], taxa[1])]
    for tip in taxa[2:]:
        trees = [new for tree in trees for new in graft(tree, tip)]
    for tree in trees:
        clades = set()

        def visit(node):
            if isinstance(node, str):
                return frozenset([node])
            descendants = visit(node[0]) | visit(node[1])
            clades.add(descendants)
            return descendants

        clades.remove(visit(tree))
        yield frozenset(clades)


def split(taxa, clade):
    return min((frozenset(clade), frozenset(taxa)-clade), key=lambda s: (len(s), sorted(s)))


def enumerate_scores(taxa, patterns, trees):
    """Independently complete missing states and match directed clades."""
    candidates = []
    for pattern, count in patterns.items():
        if pattern.count('1') < 2 or '0' not in pattern or not count:
            continue
        calls = [c if c != '?' else '01' for c in pattern]
        possible = {frozenset(t for t, value in zip(taxa, p) if value == '1')
                    for p in product(*calls)}
        candidates.append((possible, count))
    best, winners = -1, []
    for tree in trees:
        score, votes = 0, Counter()
        for completions, count in candidates:
            hits = tree & completions
            if hits:
                score += count
            if len(hits) == 1:
                votes[split(taxa, next(iter(hits)))] += count
        if score > best:
            best, winners = score, []
        if score == best:
            edges = {split(taxa, c) for c in tree if len(c) <= len(taxa)-2}
            winners.append((edges, votes))
    shared = set.intersection(*(edges for edges, _ in winners))
    return (sum(n for _, n in candidates), best, len(winners), len(trees),
            {s: min(votes[s] for _, votes in winners) for s in shared})


class InsertionTests(unittest.TestCase):
    def outcome(self, taxa, sites):
        branches, diag = infer_insertion(list(taxa), Counter(sites))
        support = {}
        for side, data in branches.items():
            self.assertIsInstance(side, frozenset)
            self.assertTrue(side <= set(taxa))
            self.assertTrue(2 <= len(side) <= len(taxa)-2)
            key = split(taxa, side)
            self.assertNotIn(key, support)
            support[key] = data['unique_loci']
            self.assertIs(type(support[key]), int)
            self.assertIs(data['eligible'], support[key] >= 3)
        return (diag['informative_loci'], diag['compatible_loci'], diag['optimal_trees'],
                diag['total_trees'], support)

    def test_uninformative(self):
        for n, total in TOTAL.items():
            taxa = 'ABCDEFG'[:n]
            ignored = {'?'*n: 5, '1'*n: 8, '0'*n: 2, '1'+'0'*(n-1): 4,
                       '11'+'?'*(n-2): 10, '110'+'?'*(n-3): 0}
            for sites in (ignored, {}):
                self.assertEqual(self.outcome(taxa, sites), (0, 0, total, total, {}))

    def test_direction_and_missing_calls(self):
        # A single known absence can polarize a gain. Its complement cannot.
        self.assertEqual(self.outcome('ABCD', {'1110': 6}), (6, 6, 3, 15, {}))
        self.assertEqual(self.outcome('ABCD', {'0001': 6}), (0, 0, 15, 15, {}))
        # AB or ABD can explain this pattern, sometimes both on the same tree.
        self.assertEqual(self.outcome('ABCD', {'110?': 8}), (8, 8, 5, 15, {}))
        self.assertEqual(self.outcome('ABCD', {'110?': 8, '1100': 2}),
                         (10, 10, 3, 15, {frozenset('AB'): 2}))

    def test_root_children_pool_unique_support(self):
        for count in (1, 2):
            self.assertEqual(self.outcome('ABCD', {'1100': count, '0011': 1}),
                             (count+1, count+1, 1, 15, {frozenset('AB'): count+1}))

    def test_weighted_loci_preserve_one_vote_margin(self):
        # Adding the two root children carries past a machine word.
        weight = (1 << 64) - 1
        sites = {'1100': weight, '0011': 1, '1010': weight}
        self.assertEqual(self.outcome('ABCD', sites),
                         (2*weight+1, weight+1, 1, 15, {frozenset('AB'): weight+1}))

    def test_ties_keep_only_shared_unrooted_splits(self):
        self.assertEqual(self.outcome('ABCD', {'1100': 6, '1001': 6}), (12, 6, 6, 15, {}))
        # One optimum has AB within ABC, the other CD within BCD. Neither
        # directed pair is shared but both imply AB|CD. The weaker has 2 votes.
        sites = {'1110': 8, '0111': 6, '1100': 2, '0011': 4}
        self.assertEqual(self.outcome('ABCD', sites), (20, 10, 2, 15, {frozenset('AB'): 2}))

    def test_taxon_and_pattern_order(self):
        sites = {'1100?': 4, '00111': 8, '1110?': 3, '00110': 7, '1?10?': 2}
        taxa = ['red', 'blue', 'oak', 'pine', 'elm']
        ref = self.outcome(taxa, sites)
        self.assertTrue(ref[-1])
        for order in permutations(range(len(taxa))):
            reordered = {''.join(p[i] for i in order): n for p, n in reversed(list(sites.items()))}
            self.assertEqual(self.outcome([taxa[i] for i in order], reordered), ref)

    def test_against_grafted_trees_and_completed_sites(self):
        rng = random.Random(3193)
        for n, count in TOTAL.items():
            taxa = ['sample_' + str(i) for i in range(n)]
            trees = list(rooted(taxa))
            self.assertEqual(len(trees), count)
            self.assertEqual(len(set(trees)), count)
            self.assertTrue(all(len(tree) == n-2 for tree in trees))
            for trial in range(3 if n == 7 else 10):
                sites = Counter()
                for _ in range(15):
                    pattern = list('110') + rng.choices('01??', k=n-3)
                    rng.shuffle(pattern)
                    sites[''.join(pattern)] += rng.randint(1, 5)
                with self.subTest(n=n, trial=trial):
                    self.assertEqual(self.outcome(taxa, sites), enumerate_scores(taxa, sites, trees))

    def test_invalid_inputs(self):
        for taxa in ('ABC', 'ABCDEFGH', 'ABCDDA', ['A', 'B', 'C', '']):
            with self.subTest(taxa=taxa), self.assertRaises(ValueError):
                self.outcome(taxa, {})
        for sites in ({'110': 1}, {'11X0': 1}, {'110?': -2}, {'1100': 2.5}, {'1100': True}):
            with self.subTest(sites=sites), self.assertRaises(ValueError):
                self.outcome('ABCD', sites)

    def test_cli_outgroup_does_not_change_inference(self):
        # No site has two known absences. Bootstrap draws must use the same
        # directed model, even with a carrier designated as display outgroup.
        states = {'1': 'PRESENT_ANNOTATED', '0': 'EMPTY_SITE_CONFIRMED', '?': 'UNRESOLVED'}
        with TemporaryDirectory() as work:
            root = Path(work)
            with (root / 'states.tsv').open('w', newline='') as f:
                writer = csv.writer(f, delimiter='\t')
                writer.writerow(['locus_id', 'genome_id', 'state'])
                for i, pattern in enumerate(['110?', '11?0'] * 40):
                    for tip, call in zip('ABCD', pattern):
                        writer.writerow([f'L{i}', tip, states[call]])
            tables = []
            for prefix, args in [('plain', []), ('carrier', ['--outgroup', 'A']),
                                 ('other', ['--outgroup', 'D'])]:
                cmd = [sys.executable, '-B', ROOT / 'scripts/tevox_tree.py', '--method', 'insertion',
                       '--states', 'states.tsv', '--bootstrap', '16', '--seed', '17', '-o', prefix]
                res = subprocess.run(cmd+args, cwd=root, capture_output=True, text=True)
                self.assertEqual(res.returncode, 0, res.stderr)
                report = json.loads((root / (prefix+'.tree.json')).read_text())
                self.assertEqual(report['method'], 'INSERTION_COMPATIBILITY')
                self.assertEqual(report['options']['method'], 'insertion')
                self.assertEqual(report['informative_loci'], 80)
                self.assertEqual(report['compatibility']['compatible_loci'], 80)
                self.assertEqual(report['compatibility']['optimal_trees'], 3)
                self.assertEqual(report['bootstrap_with_informative_loci'], 16)
                self.assertEqual(report['retained_splits'], 1)
                self.assertEqual(report['status'], 'RESOLVED')
                self.assertTrue((root / (prefix+'.tree.nwk')).read_text().strip().endswith(';'))
                with (root / (prefix+'.splits.tsv')).open() as f:
                    rows = list(csv.DictReader(f, delimiter='\t'))
                self.assertEqual(len(rows), 1)
                row = rows[0]
                self.assertEqual({row['side_a'], row['side_b']}, {'A,B', 'C,D'})
                self.assertEqual(int(row['min_unique_loci']), 40)
                self.assertEqual(float(row['bootstrap_pct']), 100.)
                self.assertEqual(row['retained'], 'true')
                tables.append(rows)
            self.assertEqual(tables[0], tables[1])
            self.assertEqual(tables[0], tables[2])


if __name__ == '__main__':
    unittest.main()

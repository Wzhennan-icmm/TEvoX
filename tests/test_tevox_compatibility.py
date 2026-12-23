"""Independent full-tree checks for maximum compatibility with missing calls."""
from collections import Counter
import csv
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from tevox_compatibility import infer


TOTAL = {4: 3, 5: 15, 6: 105, 7: 945}


def oriented(taxa, side):
    """Compare unoriented splits by retaining the side away from the first tip."""
    return frozenset(taxa).difference(side) if taxa[0] in side else frozenset(side)


def hierarchies(tips):
    """Root at the first tip's neighbour and recursively partition the others."""
    if len(tips) == 1:
        yield frozenset()
        return
    for size in range(len(tips) - 1):
        for subset in combinations(tips[1:], size):
            left = (tips[0],) + subset
            right = tuple(t for t in tips if t not in left)
            internal = frozenset(frozenset(c) for c in (left, right) if len(c) > 1)
            for ltree in hierarchies(left):
                for rtree in hierarchies(right):
                    yield internal | ltree | rtree


def brute_force(taxa, patterns, trees):
    # Complete each unknown in every possible way. A compatible tree must
    # exhibit a split corresponding to at least one of these completions.
    possible = []
    for pattern, count in patterns.items():
        if min(pattern.count('0'), pattern.count('1')) < 2:
            continue
        present = {g for g, call in zip(taxa, pattern) if call == '1'}
        unknown = [g for g, call in zip(taxa, pattern) if call == '?']
        splits = set()
        for bits in product((0, 1), repeat=len(unknown)):
            completed = present | {g for g, bit in zip(unknown, bits) if bit}
            splits.add(oriented(taxa, completed))
        possible.append((splits, count))
    scores = []
    for tree in trees:
        score = 0
        unique = Counter()
        for candidates, count in possible:
            hits = tree & candidates
            if hits:
                score += count
            if len(hits) == 1:
                unique[next(iter(hits))] += count
        scores.append((score, tree, unique))
    best = max(score for score, _, _ in scores)
    opt = [(tree, hits) for score, tree, hits in scores if score == best]
    shared = frozenset.intersection(*(tree for tree, _ in opt))
    return (sum(count for _, count in possible), best, len(opt), len(trees),
            {s: min(hits[s] for _, hits in opt) for s in shared})


class CompatibilityTests(unittest.TestCase):
    def result(self, taxa, patterns):
        branches, diag = infer(list(taxa), Counter(patterns))
        supports = {}
        for side, row in branches.items():
            self.assertIsInstance(side, frozenset)
            self.assertTrue(side <= set(taxa))
            self.assertTrue(2 <= len(side) <= len(taxa) - 2)
            key = oriented(taxa, side)
            self.assertNotIn(key, supports)
            supports[key] = row['unique_loci']
            self.assertIs(type(supports[key]), int)
            self.assertIs(row['eligible'], supports[key] >= 3)
        return (diag['informative_loci'], diag['compatible_loci'], diag['optimal_trees'],
                diag['total_trees'], supports)

    def test_all_unknown_singletons_and_zero_counts(self):
        for n, total in TOTAL.items():
            with self.subTest(n=n):
                taxa = 'ABCDEFG'[:n]
                sites = {'?' * n: 40, '1' * n: 30, '1' + '0' * (n - 1): 50,
                         '110' + '?' * (n - 3): 10, '11' + '0' * (n - 2): 0}
                self.assertEqual(self.result(taxa, sites), (0, 0, total, total, {}))
                self.assertEqual(self.result(taxa, {}), (0, 0, total, total, {}))

    def test_minimum_support_and_conflicts(self):
        for extra in (0, 1):
            self.assertEqual(self.result('ABCD', {'1100': 2, '0011': extra, '1010': 1}),
                             (3 + extra, 2 + extra, 1, 3, {frozenset('CD'): 2 + extra}))
        self.assertEqual(self.result('ABCD', {'1100': 9, '1001': 9}), (18, 9, 2, 3, {}))

    def test_tie_retains_only_shared_edges(self):
        sites = {'11000': 4, '00011': 5, '00110': 5}
        self.assertEqual(self.result('ABCDE', sites), (14, 9, 2, 15, {frozenset('CDE'): 4}))
        # The fifth taxon can attach to any edge of the four-tip optimum.
        self.assertEqual(self.result('ABCDE', {'1100?': 9}), (9, 9, 5, 15, {}))

    def test_ambiguous_loci_count_once_but_not_as_branch_support(self):
        sites = {'11000': 4, '00011': 5, '11?00': 80}
        self.assertEqual(self.result('ABCDE', sites),
                         (89, 89, 1, 15, {frozenset('CDE'): 4, frozenset('DE'): 5}))

    def test_worst_case_across_all_optima(self):
        # AB occurs in three optimal trees. In the one with CD, 1100? can
        # be explained by CD as well as AB. Only the two full sites count.
        self.assertEqual(self.result('ABCDE', {'11000': 2, '1100?': 20}),
                         (22, 22, 3, 15, {frozenset('CDE'): 2}))

    def test_permutation_and_complement_invariance(self):
        taxa = list('ABCDE')
        sites = {'11000': 5, '00011': 8, '11?00': 6, '10100': 3, '100?1': 2}
        ref = self.result(taxa, sites)
        for order in permutations(range(5)):
            perm = [taxa[i] for i in order]
            new = {''.join(p[i] for i in order).translate(str.maketrans('01', '10')): count
                   for p, count in reversed(list(sites.items()))}
            result = self.result(perm, new)
            self.assertEqual(result[:-1], ref[:-1])
            self.assertEqual({oriented(taxa, s): k for s, k in result[-1].items()}, ref[-1])

    def test_all_binary_topologies_against_independent_completions(self):
        rng = random.Random(163)
        for n, total in TOTAL.items():
            taxa = ['taxon_' + str(i) for i in range(n)]
            trees = list(hierarchies(taxa[1:]))
            self.assertEqual(len(set(trees)), total)
            self.assertTrue(all(len(t) == n - 3 for t in trees))
            for trial in range(12):
                sites = Counter()
                for _ in range(19):
                    calls = list('1100') + rng.choices('01???', k=n-4)
                    rng.shuffle(calls)
                    sites[''.join(calls)] += rng.randrange(5)
                with self.subTest(n=n, trial=trial):
                    self.assertEqual(self.result(taxa, sites), brute_force(taxa, sites, trees))

    def test_invalid_input(self):
        for taxa in ('ABC', 'ABCDEFGH', 'ABCA', ['A', 'B', 'C', '']):
            with self.subTest(taxa=taxa), self.assertRaises(ValueError):
                infer(list(taxa), Counter())
        for patterns in ({'110': 4}, {'00110': 7}, {'10.1': 1}, {'0021': 0},
                         {'1100': -1}, {'1100': 2.5}, {'1100': True}):
            with self.subTest(patterns=patterns), self.assertRaises(ValueError):
                infer(list('ABCD'), Counter(patterns))

    def test_cli_on_seven_of_eight_bundled_tips(self):
        source = ROOT / 'tests/data/multi/tree_demo.tsv.gz'
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            subset = d / 'demo.tsv.gz'
            with gzip.open(source, 'rt') as src, gzip.open(subset, 'wt', newline='') as dst:
                rows = csv.DictReader(src, delimiter='\t')
                writer = csv.DictWriter(dst, rows.fieldnames, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(r for r in rows if r['genome_id'] != 'S8')
            cmd = [sys.executable, '-B', ROOT / 'scripts/tevox_tree.py',
                   '--method', 'compatibility', '--bootstrap', '12', '--seed', '17']
            result = subprocess.run(cmd + ['--states', subset, '-o', 'seven'], cwd=d,
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads((d / 'seven.tree.json').read_text())
            self.assertEqual(report['method'], 'MAXIMUM_COMPATIBILITY')
            self.assertEqual(len(report['taxa']), 7)
            self.assertGreater(report['retained_splits'], 0)
            self.assertTrue((d / 'seven.tree.nwk').read_text().strip().endswith(';'))
            self.assertTrue((d / 'seven.tree.svg').is_file())
            invalid = subprocess.run(cmd + ['--states', source, '-o', 'eight'], cwd=d,
                                     capture_output=True, text=True)
            self.assertNotEqual(invalid.returncode, 0)
            self.assertFalse((d / 'eight.tree.json').exists())


if __name__ == '__main__':
    unittest.main()

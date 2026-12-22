"""Four-taxon voting, evidence coverage and independent exhaustive checks."""

from itertools import combinations, permutations
import json
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tevox_quartets import infer


AB = frozenset("AB")
DE = frozenset("DE")


def all_trees(taxa):
    """Enumerate binary unrooted trees as maximal compatible split sets."""
    sides = [frozenset(g) for size in range(2, len(taxa) - 1)
             for g in combinations(taxa[1:], size)]
    for tree in combinations(sides, len(taxa) - 3):
        if all(a <= b or b <= a or a.isdisjoint(b) for a, b in combinations(tree, 2)):
            yield {min((s, frozenset(taxa) - s), key=lambda x: (len(x), sorted(x)))
                   for s in tree}


class QuartetTests(unittest.TestCase):
    def test_terminal_bursts_do_not_outweigh_internal_events(self):
        patterns = {"1100": 20, "0011": 20, "1111": 200, "1000": 1000,
                    "0010": 1000, "0100": 10, "0001": 10, "1010": 4}
        branches, report = infer("ABCD", patterns)
        self.assertEqual(set(branches), {AB})
        self.assertTrue(branches[AB]["eligible"])
        self.assertEqual(report["quartet_votes"], [
            dict(taxa=list("ABCD"), ab_cd=40, ac_bd=4, ad_bc=0,
                 winner="AB|CD", status="DECISIVE")])
        json.dumps(report, allow_nan=False)

    def test_no_vote_below_threshold_or_on_a_tie(self):
        for patterns, status in [({}, "MISSING"),
                                 ({"110?": 50, "0111": 10, "0000": 7}, "MISSING"),
                                 ({"1100": 2}, "LOW_VOTES"),
                                 ({"1100": 20, "0101": 20}, "TIED")]:
            with self.subTest(patterns=patterns):
                branches, report = infer("ABCD", patterns)
                self.assertEqual(branches, {})
                self.assertEqual(report["optimal_trees"], 3)
                self.assertEqual(report["quartets_decisive"], 0)
                row, = report["quartet_votes"]
                self.assertEqual(row["status"], status)
                self.assertIsNone(row["winner"])
        self.assertIn(AB, infer("ABCD", {"1100": 2}, min_votes=2)[0])

    def test_unplaced_tip_does_not_gain_support_from_constant_sites(self):
        branches, report = infer("ABCDE", {"1100?": 100, "11111": 100})
        self.assertEqual(branches, {})
        self.assertEqual(report["optimal_trees"], 5)
        self.assertEqual(report["quartets_missing"], 4)
        self.assertEqual(report["quartets_agreeing"], 1)

    def test_twelve_tip_tree_and_uninformative_control(self):
        names = "ABCDEFGHIJKL"
        control, diagnostics = infer(names, {"1" * 12: 50, "0" * 12: 20})
        self.assertEqual(control, {})
        self.assertEqual(diagnostics["optimal_trees"], 654729075)
        sites = {"1" * k + "0" * (12 - k): 5 for k in range(2, 11)}
        branches, report = infer(names, sites)
        self.assertEqual(report["optimal_trees"], 1)
        self.assertEqual(report["quartets_agreeing"], 495)
        self.assertEqual(len(branches), 9)
        self.assertTrue(all(b["eligible"] for b in branches.values()))

    def test_sparse_votes_identify_one_split_without_a_complete_distance_matrix(self):
        patterns = {"1100?": 5, "110?0": 4}
        branches, report = infer("ABCDE", patterns)
        self.assertEqual(report["optimal_trees"], 3)
        self.assertEqual(report["pairs_covered"], 9)
        self.assertEqual(report["pairs_total"], 10)
        self.assertEqual(branches, {AB: dict(total=3, votes=2, conflicts=0, covered_tips=5,
                                             eligible=True, reason="ELIGIBLE")})

    def test_local_quartets_must_collectively_cover_every_tip(self):
        branches, report = infer("ABCDE", {"1100?": 5, "110?0": 4, "0?011": 4})
        self.assertEqual(report["optimal_trees"], 1)
        self.assertTrue(branches[AB]["eligible"])
        self.assertFalse(branches[DE]["eligible"])
        self.assertEqual(branches[DE]["reason"], "INCOMPLETE_TIP_SUPPORT")
        self.assertEqual(branches[DE]["covered_tips"], 4)

    def test_path_crossing_several_edges_is_not_reused_as_local_support(self):
        branches, report = infer("ABCDEF", {"110000": 8, "001100": 8, "000011": 8})
        self.assertEqual(set(branches), {AB, frozenset("CD"), frozenset("EF")})
        self.assertEqual(report["quartets_agreeing"], 15)
        self.assertEqual(sum(b["votes"] for b in branches.values()), 12)
        self.assertTrue(all(b["eligible"] for b in branches.values()))

    def test_local_disagreement_can_contract_a_unique_optimum(self):
        sites = ["0011??", "010?1?", "101??0", "10?01?", "0?011?", "1?00?1",
                 "1?0?10", "0??110", "?1001?", "?001?1", "?01?10", "?0?110"]
        branches, report = infer("ABCDEF", dict.fromkeys(sites, 3))
        self.assertEqual(report["optimal_trees"], 1)
        edge = branches[frozenset("AE")]
        self.assertEqual((edge["votes"], edge["conflicts"]), (2, 2))
        self.assertEqual(edge["reason"], "TIED_OR_CONFLICTING")
        self.assertFalse(edge["eligible"])

    def test_order_and_call_polarity_are_irrelevant(self):
        names = "ABCDE"
        patterns = {"11000": 4, "00110": 7, "01001": 3, "11?00": 8}
        expected = infer(names, patterns)
        for order in permutations(range(5)):
            transformed = {"".join(p[i] for i in order).translate(str.maketrans("10", "01")): n
                           for p, n in reversed(list(patterns.items()))}
            self.assertEqual(infer([names[i] for i in order], transformed), expected)

    def test_optimal_score_number_and_consensus_against_all_105_six_tip_trees(self):
        names = "ABCDEF"
        trees = list(all_trees(names))
        self.assertEqual(len(trees), 105)
        rng = random.Random(73)
        for _ in range(40):
            patterns = {}
            votes = {}
            for group in combinations(names, 4):
                if rng.random() < .3:
                    continue
                pair = frozenset(rng.sample(group, 2))
                votes[frozenset(group)] = pair
                p = "".join("1" if g in pair else "0" if g in group else "?" for g in names)
                patterns[p] = rng.randint(3, 100)
            # A displayed quartet counts once even when multiple tree edges
            # induce that same quartet. Locus depth cannot multiply the score.
            scores = [sum(any(s & q in (pair, q - pair) for s in tree)
                          for q, pair in votes.items()) for tree in trees]
            best = max(scores)
            optimal = [tree for tree, score in zip(trees, scores) if score == best]
            branches, report = infer(names, patterns)
            self.assertEqual(report["quartets_agreeing"], best)
            self.assertEqual(report["optimal_trees"], len(optimal))
            self.assertEqual(set(branches), set.intersection(*optimal))

    def test_invalid_input(self):
        for names in ("ABC", "ABCDEFGHIJKLM", "ABCA", ["A", "B", "C", ""]):
            with self.assertRaises(ValueError):
                infer(names, {})
        for patterns in ({"010": 2}, {"010?2": 4}, {"010x": 1},
                         {"1100": -1}, {"1100": .5}, {"1100": True}):
            with self.assertRaises(ValueError):
                infer("ABCD", patterns)
        for minimum in (0, -3, True, .75):
            with self.assertRaises(ValueError):
                infer("ABCD", {}, minimum)


if __name__ == "__main__":
    unittest.main()

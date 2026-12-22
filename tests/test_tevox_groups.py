"""Synthetic tests for incident-group coverage of strict-consensus edges."""

from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tevox_quartets import infer


def groups(names, *patterns):
    return infer(names, dict.fromkeys(patterns, 3), coverage="groups")[0]


class IncidentGroupTests(unittest.TestCase):
    def test_star_and_ties(self):
        self.assertEqual(groups("ABCDEF", "111111", "100000"), {})
        self.assertEqual(groups("ABCD", "1100", "1010"), {})

    def test_missing_terminal_never_placed(self):
        result, _ = infer("ABCDE", {"1100?": 100, "11111": 100}, coverage="groups")
        self.assertEqual(result, {})

    def test_one_tip_can_represent_a_binary_subtree(self):
        patterns = {"1100?": 5, "0?011": 4}
        old, diagnostics = infer("ABCDE", patterns)
        new, new_diagnostics = infer("ABCDE", patterns, coverage="groups")
        self.assertEqual(new_diagnostics, diagnostics)
        self.assertEqual(set(new), {frozenset("AB"), frozenset("DE")})
        for side, row in new.items():
            self.assertFalse(old[side]["eligible"])
            self.assertTrue(row["eligible"])
            self.assertEqual((row["covered_groups"], row["total_groups"]), (4, 4))
            self.assertEqual(row["covered_tips"], 4)
            for field in ("total", "votes", "conflicts", "covered_tips"):
                self.assertEqual(row[field], old[side][field])

    def test_polytomy_requires_each_adjacent_group(self):
        # Only AF is common to all optimum trees. The other four terminal
        # groups stay separate. B occurs only in a nonlocal comparison.
        row = groups("ABCDEF", "1001??", "0?11?0", "0?1?10")[frozenset("AF")]
        self.assertEqual((row["covered_groups"], row["total_groups"]), (5, 6))
        self.assertEqual((row["votes"], row["conflicts"]), (2, 0))
        self.assertEqual(row["reason"], "INCOMPLETE_GROUP_SUPPORT")
        self.assertFalse(row["eligible"])

    def test_polytomy_with_a_represented_subtree(self):
        # The groups incident on AB are A, B, C, D, EFG. E alone represents
        # the EFG subtree while C and D require separate observations.
        row = groups("ABCDEFG", "0000111", "110?0??", "11?00??")[frozenset("AB")]
        self.assertEqual((row["covered_groups"], row["total_groups"]), (5, 5))
        self.assertEqual(row["covered_tips"], 5)
        self.assertTrue(row["eligible"])

    def test_nested_clades_and_orientation(self):
        patterns = ("11000000", "11100000", "11110000", "00001110", "00001100")
        names = "ABCDEFGH"
        branches = groups(names, *patterns)
        edge = branches[frozenset("ABCD")]
        # Only ABC, D, EFG and H are adjacent. AB and EF are nested.
        self.assertEqual((edge["covered_groups"], edge["total_groups"]), (4, 4))
        self.assertEqual((edge["votes"], edge["total"]), (9, 9))
        self.assertEqual(branches, groups(names[::-1], *(p[::-1] for p in patterns)))
        self.assertEqual(edge, groups(names[::-1], *patterns)[frozenset("ABCD")])

    def test_crossing_multiple_edges_does_not_add_local_votes(self):
        branches = groups("ABCDE", "1100?", "0?011", "11?00")
        self.assertEqual(len(branches), 2)
        for row in branches.values():
            self.assertEqual(row["votes"], 1)
            self.assertEqual(row["covered_tips"], 4)

    def test_conflict_threshold_unchanged(self):
        patterns = ("1001??", "11?00?", "1?00?1", "?1010?", "?110?0", "?10?01", "?0?011")
        row = groups("ABCDEF", *patterns)[frozenset("ADF")]
        self.assertEqual((row["votes"], row["conflicts"]), (2, 2))
        self.assertEqual(row["covered_groups"], row["total_groups"])
        self.assertEqual(row["reason"], "TIED_OR_CONFLICTING")
        self.assertFalse(row["eligible"])

    def test_default_and_raw_diagnostics_unchanged(self):
        rng = random.Random(287)
        for _ in range(20):
            patterns = {"".join(rng.choices("0011?", k=6)): 5 for _ in range(20)}
            default, votes = infer("ABCDEF", patterns)
            self.assertEqual((default, votes), infer("ABCDEF", patterns, coverage="tips"))
            candidate, candidate_votes = infer("ABCDEF", patterns, coverage="groups")
            self.assertEqual(votes, candidate_votes)
            self.assertEqual(default.keys(), candidate.keys())
            for side, old in default.items():
                row = candidate[side]
                self.assertNotIn("total_groups", old)
                self.assertNotIn("covered_groups", old)
                for key in ("votes", "conflicts", "total", "covered_tips"):
                    self.assertEqual(row[key], old[key])
                if old["eligible"]:
                    self.assertTrue(row["eligible"])
                elif row["eligible"]:
                    self.assertEqual(old["reason"], "INCOMPLETE_TIP_SUPPORT")

    def test_invalid_coverage(self):
        with self.assertRaisesRegex(ValueError, "coverage"):
            infer("ABCD", {"1100": 8}, coverage="other")


if __name__ == "__main__":
    unittest.main()

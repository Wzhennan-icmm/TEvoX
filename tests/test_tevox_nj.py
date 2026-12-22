"""Reference trees, ordering, polytomies and input checks for TEvoX NJ."""

from itertools import combinations, permutations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tevox_nj import hierarchy, infer, newick
from tevox_phylo import Parser, pre


AB = frozenset("AB")
DE = frozenset("DE")
FIVE = tuple("ABCDE")
DISTANCES = dict(zip(combinations(FIVE, 2), [5, 9, 9, 8, 10, 10, 9, 8, 7, 3]))


def additive(taxa, branches):
    """Unit terminal edges plus the internal edges separating each pair."""
    return {(a, b): 2 + sum(length for side, length in branches.items()
                             if (a in side) != (b in side))
            for a, b in combinations(sorted(taxa), 2)}


class NeighborJoiningTests(unittest.TestCase):
    def test_five_taxon_reference_all_permutations(self):
        distances = dict(reversed(list(DISTANCES.items())))
        for order in permutations(FIVE):
            self.assertEqual(infer(order, distances), {AB: 3.0, DE: 2.0})
        self.assertEqual(distances, DISTANCES)

    def test_balanced_split_uses_lexically_first_side(self):
        # The central edge can be recovered in either orientation.
        splits = {frozenset("AD"): 2, frozenset("BE"): 3,
                  frozenset("ACD"): 1.25}
        self.assertEqual(infer("FEDCBA", additive("ABCDEF", splits)), splits)
        self.assertEqual(infer("DCBA", additive("ABCD", {frozenset("CD"): 2})),
                         {AB: 2})

    def test_unresolved_and_zero_length_edges(self):
        for size in (3, 4, 7):
            names = "ABCDEFG"[:size]
            for distance in (0, 0.1, 1, 1e308):
                d = dict.fromkeys(combinations(names, 2), distance)
                self.assertEqual(infer(names, d), {})
        self.assertEqual(infer(FIVE, additive(FIVE, {AB: 0, DE: 2})), {DE: 2})
        self.assertFalse(infer("ABCD", additive("ABCD", {AB: 1e-13})))
        self.assertGreater(infer("ABCD", additive("ABCD", {AB: 1e-8}))[AB], 1e-12)

    def test_nonmetric_data_do_not_inflate_lengths(self):
        # This tree has a negative terminal A limb. The two internal edges
        # still have their original lengths and no negative edge is emitted.
        d = dict(zip(combinations(FIVE, 2), [1, 6, 5, 5, 9, 8, 8, 7, 7, 2]))
        self.assertEqual(infer(FIVE, d), {AB: 3, DE: 2})

    def test_invalid_distances(self):
        for invalid in (-1, float("nan"), float("inf"), True, None, "5"):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                infer(FIVE, {**DISTANCES, ("A", "B"): invalid})
        for key in (("A", "A"), ("A", "Z"), ("B", "A")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                infer(FIVE, {**DISTANCES, key: 2})
        missing = DISTANCES.copy()
        del missing["B", "C"]
        with self.assertRaisesRegex(ValueError, "missing distance"):
            infer(FIVE, missing)


class TopologyTests(unittest.TestCase):
    def test_root_and_ordered_children(self):
        root, edges = hierarchy(FIVE, [AB, DE], outgroup="E")
        self.assertEqual(root, frozenset(FIVE))
        self.assertEqual(edges[root], (frozenset("E"), frozenset("ABCD")))
        self.assertEqual(edges[frozenset("ABCD")], (frozenset("ABC"), frozenset("D")))
        self.assertEqual(edges[frozenset("ABC")], (AB, frozenset("C")))
        self.assertEqual(edges[AB], (frozenset("A"), frozenset("B")))
        self.assertEqual(len(edges), 4)

    def test_topology_and_support_follow_rerooting(self):
        support = {AB: 97.125, DE: 80}
        self.assertEqual(newick(FIVE, [DE, AB]), "(A,B,(C,(D,E)));")
        self.assertEqual(newick(FIVE, [DE, AB], support, "E"),
                         "(E,(((A,B)97.12,C)80,D));")
        # Removing DE must contract that edge and remove only its support.
        self.assertEqual(newick(FIVE, [AB], support), "(A,B,(C,D,E)97.12);")
        self.assertEqual(newick("DCBA", [AB, frozenset("CD")], {AB: 100}),
                         "(A,B,(C,D)100);")
        self.assertEqual(newick("ABC", [], {}, "C"), "(C,(A,B));")
        self.assertEqual(newick("BAC", []), "(A,B,C);")

    def test_round_trip_fitch_parser(self):
        names = ("B73", "Mo17", "rice_1", "rice-2", "O.sativa")
        group = frozenset(names[:2])
        for outgroup in (None, *names):
            tree = newick(names, [group], {group: 92.5}, outgroup)
            self.assertNotIn(":", tree)
            self.assertEqual(tree.count(")92.5"), 1)
            root = Parser(tree).parse()
            self.assertCountEqual([node.name for node in pre(root) if node.tip], names)

    def test_invalid_trees(self):
        for names in (("A", "B"), ("A", "B", "A"), ("A", "B", "bad name"),
                      ("A", "B", "bad;"), ("A", "B", "")):
            with self.subTest(names=names), self.assertRaises(ValueError):
                newick(names, [])
        for bad in ("A", "AZ", "ABCD", "AC"):
            with self.subTest(split=bad), self.assertRaises(ValueError):
                newick(FIVE, [AB, frozenset(bad)])
        with self.assertRaises(ValueError):
            newick(FIVE, [], outgroup="unknown")
        for value in (-1, 101, float("nan"), float("inf")):
            with self.subTest(support=value), self.assertRaises(ValueError):
                newick(FIVE, [AB], {AB: value})


if __name__ == "__main__":
    unittest.main()

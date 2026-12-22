"""CLI regressions for shared insertions, conservative splits and Fitch handoff."""
import csv
import gzip
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from tevox_phylo import Parser, fitch, pre

CLI = ROOT / "scripts/tevox_tree.py"
PHYLO = ROOT / "scripts/tevox_phylo.py"
STATES = {"1": ("PRESENT_ANNOTATED", "true", 1),
          "0": ("EMPTY_SITE_CONFIRMED", "true", 0),
          "u": ("PRESENT_UNANNOTATED", "true", 0),
          "?": ("UNCALLABLE", "false", 0),
          "f": ("PRESENT_ANNOTATED", "false", 1),
          "g": ("ASSEMBLY_GAP", "false", 0),
          "d": ("FAMILY_OR_BOUNDARY_DISCORDANCE", "true", 0),
          "s": ("STRUCTURAL_ALTERNATIVE", "true", 0),
          "2": ("PRESENT_ANNOTATED", "true", 2)}


class TreeCLI(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def make(self, patterns, name="input.tsv", reverse=False):
        lines = ["locus_id\tgenome_id\tstate\tclaimable\tcopy_count"]
        rows = []
        for i, seq in enumerate(patterns):
            for g, code in zip("ABCDEFG", seq):
                if code != "-":
                    rows.append("\t".join(map(str, (f"L{i:04}", g, *STATES[code]))))
        lines.extend(reversed(rows) if reverse else rows)
        file = self.root / name
        file.write_text("\n".join(lines) + "\n")
        return file

    def call(self, table, *extra, name="test", error=False):
        result = subprocess.run([sys.executable, CLI, "--states", table, "-o", name, *extra],
                                cwd=self.root, text=True, capture_output=True)
        self.assertEqual(bool(result.returncode), error, result.stdout + result.stderr)
        if not error:
            return json.loads((self.root / (name + ".tree.json")).read_text())

    def rows(self, suffix):
        with (self.root / (suffix + ".tsv")).open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_two_taxa_counts_unknown_ancestral_empty_and_masks(self):
        data = self.make(["11", "1u", "10", "01", "00", "1g", "f1", "d1", "1s", "1-", "12"])
        result = self.call(data)
        self.assertEqual(result["status"], "PAIR_ONLY")
        self.assertFalse((self.root / "test.tree.nwk").exists())
        pair, = self.rows("test.pairs")
        self.assertEqual([pair[k] for k in ["shared", "a_only", "b_only", "both_empty",
                                             "not_comparable", "comparable", "union", "jaccard"]],
                         ["2", "1", "1", "1", "5", "5", "4", "0.5"])
        self.assertEqual(self.rows("test.excluded")[0]["reason"], "MULTICOPY")
        self.call(data, "--multicopy", "collapse", name="collapsed")
        self.assertEqual(self.rows("collapsed.pairs")[0]["shared"], "3")
        self.call(data, "--annotated-only", "--complete-only", name="strict")
        row, = self.rows("strict.pairs")
        self.assertEqual((row["shared"], row["union"], row["not_comparable"]), ("1", "3", "0"))

    def test_no_union_is_not_perfect_similarity(self):
        for i, patterns in enumerate([["00", "?1"], ["11?", "1?1"], ["222"]]):
            r = self.call(self.make(patterns), name=f"m{i}")
            self.assertEqual(r["status"], "INSUFFICIENT_OVERLAP")
            self.assertFalse((self.root / f"m{i}.tree.nwk").exists())
            self.assertIn(".", [p["jaccard"] for p in self.rows(f"m{i}.pairs")])
        self.call(self.make(["11"]), "--min-union", "2", name="few")
        self.assertEqual(self.rows("few.pairs")[0]["distance"], ".")

    def test_permutation_gzip_outgroup_and_fitch(self):
        patterns = ["11000", "00110", "11110", "00001"] * 20
        data = self.make(patterns)
        reverse = self.make(patterns, "reverse.tsv", reverse=True)
        gz = self.root / "shuffled.tsv.gz"
        gz.write_bytes(gzip.compress(reverse.read_bytes()))
        for name, path in (("rooted", data), ("gz", gz.with_suffix(""))):
            result = self.call(path, "--outgroup", "E", "--bootstrap", "50", name=name)
            self.assertEqual(result["retained_splits"], 2)
        for suffix in ("tree.nwk", "tree.svg", "pairs.tsv", "splits.tsv", "distances.tsv",
                       "neighbors.tsv", "matrix.tsv"):
            self.assertEqual((self.root / ("rooted." + suffix)).read_bytes(),
                             (self.root / ("gz." + suffix)).read_bytes())
        ElementTree.parse(self.root / "rooted.tree.svg")
        row = self.rows("rooted.pairs")[0]
        self.assertEqual((row["shared_outgroup_empty"], row["union_outgroup_empty"]), ("40", "40"))
        self.assertEqual(self.rows("rooted.neighbors")[0]["nearest"], "B")
        self.assertEqual((self.root / "rooted.tree.nwk").read_text().strip(),
                         "(E,((A,B)100,(C,D)100));")
        subprocess.run([sys.executable, PHYLO, "--matrix", "rooted.matrix.tsv",
                        "--tree", "rooted.tree.nwk", "-o", "events"], cwd=self.root,
                       check=True, capture_output=True)
        nodes = [r["node"] for r in self.rows("events.ancestral_states") if r["locus_id"] == "L0000"]
        self.assertEqual(len(set(nodes)), 9)

    def test_uninformative_or_unplaced_taxa(self):
        # E lacks evidence at every informative site. The single incomplete
        # pattern must not manufacture AB and CD branches with 100% support.
        for i, patterns in enumerate([["1100?", "11111"], ["1000", "0100", "0010", "0001"],
                                       ["1111"], ["110", "101", "011"]]):
            r = self.call(self.make(patterns * 30), name=f"c{i}")
            self.assertEqual(r["status"], "UNRESOLVED")
            self.assertEqual(r["retained_splits"], 0)
        self.assertEqual(self.rows("c3.neighbors")[0]["status"], "TIED")

    def test_conflicting_patterns_are_contracted(self):
        r = self.call(self.make(["1100", "1010"] * 50), "--min-support", "90")
        self.assertEqual(r["status"], "UNRESOLVED")
        self.assertTrue(all(s["retained"] == "false" for s in self.rows("test.splits")))

    def test_dual_state_and_position_gates(self):
        file = self.root / "signals.tsv"
        header = "locus_id genome_id state claimable copy_count technical_state contig start end member_ids"
        lines = [header.replace(" ", "\t")]
        for i, (start, value) in enumerate([(1, "a,1"), (1, "b,1"), (3, "c,1"), (4, "d,1")]):
            lines.append(f"L{i}\tA\tPRESENT_ANNOTATED\ttrue\t1\tCALLABLE\tchr1\t{start}\t9\t{value}")
            tech = "GAP" if i == 3 else "CALLABLE"
            lines.append(f"L{i}\tB\tEMPTY_SITE_CONFIRMED\ttrue\t0\t{tech}\tchr1\t6\t6\t.")
        file.write_text("\n".join(lines))
        r = self.call(file)
        self.assertEqual(r["input_qc"]["excluded_loci"], {"REUSED_POSITIVE": 2})
        self.assertEqual(self.rows("test.pairs")[0]["union"], "1")
        self.assertEqual(self.rows("test.matrix")[1]["B"], "?")

    def test_quartet_uses_common_sites_and_ignores_private_bursts(self):
        data = self.make(["1100"] * 20 + ["0011"] * 20 + ["1111"] * 200
                         + ["1000", "0010"] * 1000 + ["0100", "0001"] * 10 + ["1010"] * 4)
        old = self.call(data, "--bootstrap", "50", name="jaccard")
        new = self.call(data, "--bootstrap", "50", "--method", "quartet", name="q")
        self.assertEqual(new["method"], "MAXIMUM_QUARTET_AGREEMENT")
        self.assertEqual(new["status"], "RESOLVED")
        for suffix in (".pairs.tsv", ".matrix.tsv", ".distances.tsv"):
            self.assertEqual(old["output_sha256"][suffix], new["output_sha256"][suffix])
        row, = self.rows("q.quartets")
        self.assertEqual((row["ab_cd"], row["ac_bd"], row["winner"]), ("40", "4", "AB|CD"))
        split, = self.rows("q.splits")
        self.assertEqual((split["side_a"], split["retained"]), ("A,B", "true"))
        self.assertNotEqual(self.rows("jaccard.splits")[0]["side_a"], split["side_a"])
        self.assertFalse((self.root / "jaccard.quartets.tsv").exists())

    def test_quartet_partial_consensus_and_abstention(self):
        r = self.call(self.make(["1100?", "110?0"] * 25), "--method", "quartet")
        self.assertEqual(r["status"], "PARTIALLY_RESOLVED")
        self.assertEqual(r["scored_pairs"], 7)  # three pairs lack a shared union of insertions
        self.assertEqual(r["quartets"]["optimal_trees"], 3)
        self.assertEqual(r["retained_splits"], 1)
        self.assertEqual(self.rows("test.splits")[0]["side_a"], "A,B")
        for i, data in enumerate([["1100", "1010"] * 9, ["1100"] * 2, ["1100?"] * 9]):
            summary = self.call(self.make(data), "--method", "quartet", name=f"q{i}")
            self.assertEqual(summary["status"], "UNRESOLVED")
            self.assertTrue((self.root / f"q{i}.tree.nwk").is_file())
        self.call(self.make(["111"]), "--method", "quartet", name="bad", error=True)
        self.call(self.make(["1100"]), "--min-quartet-votes", "2", name="bad", error=True)
        self.call(self.make(["1100"]), "--method", "quartet", "--min-quartet-votes", "0",
                  name="bad", error=True)

    def test_reject_invalid_input_and_collisions(self):
        for options in (("--outgroup", "M"), ("--min-union", "0"), ("--bootstrap", "-1"),
                        ("--min-support", "nan"), ("--bootstrap", "0", "--min-support", "40")):
            self.call(self.make(["111"]), *options, error=True)
        data = self.make(["10"])
        valid = data.read_text()
        for invalid in (valid + valid.splitlines()[1], valid.replace("PRESENT_ANNOTATED", "NO"),
                        valid.replace("\tA\t", "\tA;X\t"), valid.replace("true", "bad")):
            data.write_text(invalid)
            self.call(data, error=True)
        self.assertFalse((self.root / "test.tree.json").exists())
        data.write_text(valid)
        old = self.root / "test.tree.nwk"
        old.write_text("prior")
        self.call(data, error=True)
        self.assertEqual(old.read_text(), "prior")
        self.assertFalse((self.root / "test.matrix.tsv").exists())

    def test_group_coverage_preserves_votes_and_requires_quartets(self):
        data = self.make(["1100?", "0?011"] * 25)
        self.call(data, "--quartet-coverage", "groups", error=True)
        base = self.call(data, "--method", "quartet", name="tips")
        self.assertEqual(base["status"], "UNRESOLVED")
        alt = self.call(data, "--method", "quartet", "--quartet-coverage", "groups", name="g")
        self.assertEqual(alt["retained_splits"], 2)
        for key in [".matrix.tsv", ".quartets.tsv", ".pairs.tsv"]:
            self.assertEqual(base["output_sha256"][key], alt["output_sha256"][key])
        for row in self.rows("g.splits"):
            self.assertEqual((row["covered_tips"], row["covered_groups"], row["total_groups"]),
                             ("4", "4", "4"))
        empty = self.call(self.make(["1100?", "11111"] * 15), "--method", "quartet",
                          "--quartet-coverage", "groups", name="missing")
        self.assertEqual(empty["retained_splits"], 0)
        self.assertEqual(self.rows("missing.splits"), [])

    def test_native_pair_and_graph(self):
        binary = Path(os.environ.get("TEVOX_BIN", ROOT / "tevox")).resolve()
        samples = ROOT / "tests/data/v05/global"
        subprocess.run([binary, "graph", "--manifest", samples / "manifest.tsv",
                        "--alignments", samples / "alignments.tsv", "--flank", "20",
                        "--candidate-window", "10", "--gzip-output", "-o", "native"],
                       cwd=self.root, capture_output=True, check=True)
        for name in ("instances", "states"):
            self.call("native." + name + ".tsv", name=name)
        for suffix in ("matrix.tsv", "pairs.tsv", "excluded.tsv"):
            self.assertEqual((self.root / ("instances." + suffix)).read_bytes(),
                             (self.root / ("states." + suffix)).read_bytes())
        self.call(ROOT / "tests/golden/pair.states.tsv", name="old")
        self.assertGreater(int(self.rows("old.pairs")[0]["union"]), 0)


class Parsimony(unittest.TestCase):
    def test_all_optima_on_multifurcations(self):
        root = Parser("(O,(A,B,(C,D,E)));").parse()
        nodes = list(pre(root))
        tips = {n.name: {int(n.name in "CD")} for n in nodes if n.tip}
        internal = [n for n in nodes if not n.tip]
        optima = []
        for assignment in product((0, 1), repeat=len(internal)):
            states = {n: min(tips[n.name]) for n in nodes if n.tip}
            states.update(zip(internal, assignment))
            optima.append((sum(states[n] != states[n.parent] for n in nodes if n.parent), states))
        score, possible, chosen = fitch(root, tips)
        self.assertEqual(score, min(k for k, _ in optima))
        self.assertIn((score, chosen), optima)
        for node in nodes:
            self.assertEqual(possible[node], {s[node] for k, s in optima if k == score})
        self.assertEqual(possible[internal[-1]], {0, 1})


if __name__ == "__main__":
    unittest.main()

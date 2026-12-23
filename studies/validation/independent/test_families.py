"""Independent controls for family filtering, sampling units and unique edge evidence."""
from collections import Counter
import csv
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import families


TAXA = list("ABCD")


def fixture(path, rows):
    with path.open("w", newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(["locus_id", *TAXA, "families", "positions", "original_members",
               "unique_split_in_single_optimum", "new_calls"])
        for name, pattern, family, positions in rows:
            if not positions:
                positions = ",".join(f"{g}/contig_{name}:40-50" for g, call in zip(TAXA, pattern)
                                     if call != "?")
            # The old split is deliberately false. A single direct annotated
            # member and projected positives are distinguished in exports.
            write([name, *pattern, family, positions, "A/a"+name, "A,C", "."])


class FamilyTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.file = self.root/"evidence.tsv"

    def test_aliases_and_exclusions(self):
        rows = [("one", "1100", "Gypsy6A_LTR,GYPSY6A_LTR", ""),
                ("two", "1100", "gypsy6A_I-int", ""),
                ("three", "1010", "Dnarep1_DM,FB4_DM", ""),
                ("four", "1010", "FB4_DM,dna-rep_1_dm", ""),
                ("five", "1010", "FB4_DM,?", ""),
                ("six", "1010", "FOO,Bar", ""),
                ("seven", "1010", ".", ""),
                ("eight", "1010", "NA", ""),
                ("nine", "1111", "TEXT", ""),
                ("ten", "1100", "DNAREP10_DM", "")]
        fixture(self.file, rows)
        _, patterns, names, tracks, info = families.read_evidence(self.file)
        self.assertEqual(patterns, dict(one="1100", two="1100", ten="1100"))
        self.assertEqual(names, dict(one="GYPSY6A", two="GYPSY6A", ten="DNAREP10_DM"))
        self.assertEqual(info["excluded"]["DNAREP1_DM"], ["four", "three"])
        self.assertEqual(info["excluded"]["multiple_families"], ["six"])
        self.assertEqual(info["excluded"]["missing_or_ambiguous"], ["eight", "five", "seven"])
        self.assertEqual(info["excluded"]["uninformative"], ["nine"])
        self.assertEqual(sum(map(len, tracks.values())), 12)

    def test_projections_and_zero_length_empties_join_blocks_across_samples(self):
        # Only direct annotation A is scattered. B projections connect a/b at
        # precisely 50 kb. C empty cuts connect b/c and stop >50 kb before d.
        rows = [("a", "110?", "P", "A/y:1-2,B/q:100-180,C/s:10-10"),
                ("b", "110?", "P", "A/z:1-2,B/q:50180-50200,C/s:80000-80000"),
                ("c", "110?", "S", "A/w:1-2,B/r:1-2,C/s:130000-130000"),
                ("d", "110?", "T", "A/q:1-2,B/p:1-2,C/s:180001-180001")]
        fixture(self.file, rows)
        _, patterns, _, tracks, _ = families.read_evidence(self.file)
        self.assertEqual(families.components(patterns, tracks), [["a", "b", "c"], ["d"]])

    def test_optional_family_exclusion(self):
        labels = ["tart_DV", "Tart-DV_I-int", "TART.dv_LTR", "TARTDV-INT", "TART_DV,FB4_DM",
                  "DNAREP1_DM,TART_DV", "TART_DV2", "TART_DM", "TART_DV-like", "ATART_DV"]
        fixture(self.file, [(str(i), "1100", label, "") for i, label in enumerate(labels)])
        legacy = families.read_evidence(self.file)
        self.assertEqual(legacy, families.read_evidence(self.file, exclude=["dnarep1_dm"]))
        self.assertIn("0", legacy[1])
        _, patterns, _, tracks, info = families.read_evidence(self.file, exclude=["TART_DV"])
        self.assertEqual(set(patterns), set("6789"))
        self.assertEqual(sum(map(len, tracks.values())), 16)
        self.assertEqual(info["excluded_families"], ["DNAREP1_DM", "TART_DV"])
        self.assertEqual(info["excluded"], {"TART_DV": list("01234"), "DNAREP1_DM": ["5"]})
        for bad in ["", "?", ".", "UNKNOWN", "one,two", "TART*"]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                families.read_evidence(self.file, exclude=[bad])

    def test_repeatable_family_option_affects_states_and_bootstrap(self):
        fixture(self.file, [(str(i), "1100", label, "") for i, label in enumerate(
            ["dnarep_1", "TART_DV", "X_I-int", "Y", "Z"])])
        matrix, states, output = [self.root/p for p in ("m.tsv", "s.tsv", "o.json")]
        cmd = [sys.executable, "-B", str(Path(families.__file__)), "--evidence", str(self.file),
               "--matrix", str(matrix), "--states", str(states), "--output", str(output),
               "--exclude-family", "tart_dv", "--exclude-family", "X_LTR",
               "--exclude-family", "TART-DV"]
        subprocess.run(cmd, check=True)
        report = json.loads(output.read_text())
        self.assertEqual(report["filtering"]["excluded_families"], ["DNAREP1_DM", "TART_DV", "X"])
        self.assertEqual(report["bootstrap"]["families"]["units"], 2)
        self.assertEqual(set(report["leave_one_family_out"]), {"Y", "Z"})
        for path in [states, matrix]:
            with path.open() as f:
                self.assertEqual({r["locus_id"] for r in csv.DictReader(f, delimiter="\t")}, {"3", "4"})

    def test_bad_rows(self):
        for rows in ([("a", "1100", "Z", ""), ("a", "1111", "Z", "")],
                     [("a", "1?11", "Z", ""), ("b", "110x", "Z", "")],
                     [("a", "110?", "Z", "A/y:1-2,A/z:100-180,C/s:10-10")],
                     [("a", "110?", "Z", "A/y:1-2,C/s:10-10")],
                     [("a", "110?", "Z", "A/y:2-1,B/r:1-2,C/s:10-10")]):
            with self.subTest(rows=rows):
                fixture(self.file, rows)
                with self.assertRaises(ValueError):
                    families.read_evidence(self.file)

    def test_complete_family_deletion_changes_consensus(self):
        # Contradictory family A,B and family A,C have four vs. three sites.
        pats = {str(i): "1100" if i < 4 else "1010" for i in range(7)}
        labels = {k: ("X" if p == "1100" else "Y") for k, p in pats.items()}
        result = families.analyze(TAXA, pats, labels, {})
        edge = result["full_sample"]["branches"]["A,B"]
        self.assertTrue(edge["eligible"])
        self.assertEqual(edge["families_in_all"], {"X": list("0123")})
        self.assertEqual(result["leave_one_family_out"]["X"]["lost"], ["A,B"])
        self.assertEqual(result["leave_one_family_out"]["X"]["gained"], ["A,C"])
        self.assertEqual(result["leave_one_family_out"]["Y"]["lost"], [])
        rng = random.Random(41)
        # Either family occurs twice or each occurs once. X wins in a mixed draw.
        hits = Counter("A,C" if rng.choices(["X", "Y"], k=2) == ["Y", "Y"]
                       else "A,B" for _ in range(2000))
        audit = result["bootstrap"]["families"]
        self.assertEqual(audit["units"], 2)
        self.assertEqual(audit["min_loci"], 6)
        self.assertEqual(audit["max_loci"], 8)
        self.assertEqual(audit["eligible_replicates"], {**hits, "A,D": 0})
        self.assertEqual(len(list(families.splits(list("ABCDEF")))), 25)

    def test_tied_roots_minimum_is_not_intersection(self):
        pats = {str(i): p for i, p in enumerate(
            ["1110"]*8 + ["0111"]*6 + ["1100"]*2 + ["0011"]*4)}
        labels = {k: "X" if int(k) < 16 else "Y" for k in pats}
        outcome = families.fit(TAXA, pats, labels)
        self.assertEqual(outcome["optimal_trees"], 2)
        branch = outcome["branches"]["A,B"]
        self.assertEqual(branch["min_unique_loci"], 2)
        self.assertEqual(branch["unique_in_all"], [])
        self.assertEqual(branch["unique_in_some_only"], list(map(str, range(14, 20))))
        self.assertEqual(branch["families_in_some_only"], ["X", "Y"])

    def test_tied_optima_can_pass_count_but_fail_shared_evidence(self):
        pats = {str(i): p for i, p in enumerate(
            ["1110"]*8 + ["0111"]*6 + ["1100"]*3 + ["0011"]*5)}
        outcome = families.fit(TAXA, pats, {k: k for k in pats})
        self.assertEqual(outcome["optimal_trees"], 2)
        self.assertEqual(outcome["branches"]["A,B"]["min_unique_loci"], 3)
        self.assertEqual(outcome["eligible"], ["A,B"])
        self.assertEqual(outcome["common_eligible"], [])

    def test_stability_rejects_single_family_support(self):
        pats = {str(i): "1100" for i in range(9)}
        grouped = families.analyze(TAXA, pats, {k: "X" for k in pats}, {})
        separate = families.analyze(TAXA, pats, {k: str(int(k)//3) for k in pats}, {})
        self.assertEqual(grouped["bootstrap"]["loci"]["common_support_pct"]["A,B"], 100)
        self.assertEqual(grouped["stability"]["A,B"]["failed_gates"],
                         ["few_families", "absent_after_family_removal"])
        self.assertTrue(separate["stability"]["A,B"]["stable"])
        self.assertEqual(sum(x["stable"] for x in separate["stability"].values()), 1)

    def test_all_excluded_gives_no_signal(self):
        fixture(self.file, [("one", "1100", "DNAREP1_DM", "")])
        taxa, patterns, names, tracks, _ = families.read_evidence(self.file)
        report = families.analyze(taxa, patterns, names, tracks)
        self.assertEqual(report["full_sample"]["eligible"], [])
        self.assertEqual(sum(report["bootstrap"]["loci"]["eligible_replicates"].values()), 0)

    def test_exports_and_no_overwrite(self):
        rows = [(str(i), "1100", "X" if i < 3 else "Y", "") for i in range(6)]
        fixture(self.file, rows+[("removed", "1010", "Dnarep1_dm", "")])
        matrix, states, output = [self.root/p for p in ("m.tsv", "s.tsv", "o.json")]
        cmd = [sys.executable, "-B", str(Path(families.__file__)), "--evidence", str(self.file),
               "--matrix", str(matrix), "--states", str(states), "--output", str(output)]
        subprocess.run(cmd, check=True)
        report = json.loads(output.read_text())
        self.assertEqual(report["full_sample"]["eligible"], ["A,B"])
        self.assertNotIn("removed", states.read_text())
        self.assertIn("0\tB\tPRESENT_UNANNOTATED", states.read_text())
        self.assertEqual(len(matrix.read_text().splitlines()), 7)
        second = subprocess.run(cmd, capture_output=True, text=True)
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("fresh", second.stderr)


if __name__ == "__main__":
    unittest.main()

"""Small artificial chain files for the independent position audit."""
from contextlib import redirect_stdout
import csv
import gzip
import io
from itertools import product
from pathlib import Path
import tempfile
import unittest

import check_chains as cc


class ChainChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.paths = {s: self.root / (s + ".chain.gz") for s in ("A", "B")}

    def case(self, source="+", target="+", add_source="", add_target="", **overrides):
        s = 300 if source == "+" else 400
        self.paths["A"].write_bytes(gzip.compress(
            (f"##metadata\nchain 1 dm 1000 + 200 500 a 1000 {source} {s} {s+300} 1\n"
             f"300\n\n{add_source}").encode()))
        self.paths["B"].write_bytes(gzip.compress(
            (f"chain 1 dm 1000 + 200 500 b 1000 {target} 100 340 1\n"
             f"120\t60\t0\n120\n\n{add_target}").encode()))
        point = 220 if target == "+" else 780
        row = dict(zip(cc.REQUIRED, ["A", "a", 420, 480, "B", "b",
                                     point, point, "+" if source == target else "-"]))
        row.update(overrides)
        return row

    def assess(self, *args, **opts):
        row = self.case(*args, **opts)
        return cc.assess(row, *cc.maps(self.paths, [row]))

    def test_zero_length_all_orientations(self):
        for source, target in product("+-", repeat=2):
            with self.subTest(source=source, target=target):
                r = self.assess(source, target)
                self.assertEqual(r["chain_left_bp"], 100)
                self.assertEqual(r["chain_right_bp"], 100)
                self.assertEqual((r["chain_max_error"], r["chain_100"]), (0, "MATCH"))

    def test_reverse_nonempty(self):
        row = self.case("+", "-", target_start=600, target_end=780)
        self.paths["B"].write_bytes(gzip.compress(
            b"chain 1 dm 1000 + 200 500 b 1000 - 100 520 1\n120 60 180\n120\n"))
        r = cc.assess(row, *cc.maps(self.paths, [row]))
        self.assertEqual((r["chain_left_pos"], r["chain_right_pos"]), (780, 600))
        self.assertEqual(r["chain_max_error"], 0)

    def test_both_cutoffs_use_the_worse_side(self):
        for delta in (0, 100, 101, 500, 501):
            r = self.assess(target_end=220 + delta)
            self.assertEqual(r["chain_100"], "MATCH" if delta <= 100 else "CONFLICT")
            self.assertEqual(r["chain_500"], "MATCH" if delta <= 500 else "CONFLICT")

    def test_ambiguous_in_both_directions(self):
        src = "chain 1 dm 1000 + 800 900 a 1000 + 320 420 2\n100\n"
        dst = "chain 1 dm 1000 + 800 900 b 1000 + 120 220 2\n100\n"
        for opts in (dict(add_source=src), dict(add_target=dst)):
            self.assertEqual(self.assess(**opts)["chain_500"], "AMBIGUOUS")

    def test_missing_and_inconsistent(self):
        self.assertEqual(self.assess(source_contig="other")["chain_500"], "UNAVAILABLE")
        self.assertEqual(self.assess(source_start=318)["chain_500"], "UNAVAILABLE")
        self.assertEqual(self.assess(target_contig="other")["chain_reason"], "CONTIG")
        self.assertEqual(self.assess(strand="-")["chain_reason"], "STRAND")

    def test_preserve_metadata_and_empty_input(self):
        row = self.case()
        row["sample_tag"] = "unchanged"
        for i in range(2):
            calls = self.root / "calls.tsv"
            with calls.open("w") as f:
                writer = csv.DictWriter(f, fieldnames=list(row), delimiter="\t")
                writer.writeheader()
                if i:
                    writer.writerow(row)
            out = self.root / f"out{i}.tsv"
            with redirect_stdout(io.StringIO()):
                cc.check(self.paths, calls, out)
            with out.open() as f:
                observed = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(observed), i)
            if i:
                self.assertEqual(observed[0]["sample_tag"], "unchanged")


if __name__ == "__main__":
    unittest.main()

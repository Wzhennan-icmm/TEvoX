"""End-to-end tests for directed TE-specific genomic PAF supplements."""

import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(os.environ.get("TEVOX_BIN", ROOT / "tevox")).resolve()


def match(start=0, end=600, te="focal"):
    size = end - start
    return (f"x\t1000\t{start}\t{end}\t+\tx\t1000\t{start}\t{end}\t"
            f"{size}\t{size}\t60\tcg:Z:{size}=\tqt:Z:{te}")


class TargetedPafTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        for genome in ("A", "B"):
            (self.d / f"{genome}.fa").write_text(
                ">x\n" + "A" * 1000 + "\n>y\n" + "A" * 1000 + "\n")
        (self.d / "A.bed").write_text(
            "x\t200\t240\tfocal\t0\t+\tF\tDNA\n"
            "x\t400\t440\tother\t0\t+\tF\tDNA\n"
            "y\t300\t340\telsewhere\t0\t+\tF\tDNA\n")
        (self.d / "B.bed").write_text("x\t400\t440\treverse\t0\t+\tF\tDNA\n")
        (self.d / "genomes.tsv").write_text("A\tA.fa\tA.bed\nB\tB.fa\tB.bed\n")

    def graph(self, record, *args, fmt="te-paf", extra="", reject=False):
        (self.d / "main.paf").write_text(record + "\n")
        (self.d / "alignments.tsv").write_text(
            f"A\tB\t{fmt}\tmain.paf\n" + extra)
        result = subprocess.run(
            [BIN, "graph", "--manifest", "genomes.tsv", "--alignments",
             "alignments.tsv", "--flank", "20", "--candidate-window", "10",
             "--output", "out", *args], cwd=self.d, capture_output=True, text=True)
        if reject:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("te-paf", result.stderr)
            self.assertFalse((self.d / "out.run.json").exists())
        else:
            self.assertEqual(result.returncode, 0, result.stderr)

    def rows(self, table):
        with (self.d / f"out.{table}.tsv").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_one_native_te_only(self):
        self.graph(match())
        counts = json.loads((self.d / "out.run.json").read_text())["counts"]
        self.assertEqual(counts["alignment_views"], 2)
        self.assertEqual(counts["native_evidence_groups"], 1)
        evidence, = self.rows("evidence")
        self.assertEqual(evidence["origin"], "NATIVE")
        self.assertEqual(evidence["source_te_id"], "focal")
        self.assertEqual(evidence["legacy_state"], "PRESENT_UNANNOTATED")
        for row in self.rows("decisions"):
            if row["source_te_id"] != "focal":
                self.assertEqual(row["decision_code"], "NO_SPANNING_ALIGNMENT")
        self.assertFalse(self.rows("edges"))

    def test_annotated_target_and_same_id_in_reverse_view(self):
        (self.d / "B.bed").write_text("x\t200\t240\tfocal\t0\t+\tF\tDNA\n")
        self.graph(match())
        edge, = self.rows("edges")
        self.assertEqual(edge["selected"], "true")
        self.assertEqual(edge["independent_reciprocal"], "false")
        evidence, = self.rows("evidence")
        self.assertEqual(evidence["query_genome_id"], "A")
        # An explicitly supplied native return mapping is a separate window.
        (self.d / "back.paf").write_text(match() + "\n")
        self.graph(match(), extra="B\tA\tte-paf\tback.paf\n")
        edge, = self.rows("edges")
        self.assertEqual(edge["independent_reciprocal"], "true")

    def test_empty_site_on_either_strand_and_low_quality_veto(self):
        for strand, cg, pos in [("+", "200=40I360=", "200"), ("-", "360=40I200=", "360")]:
            with self.subTest(strand=strand):
                record = (f"x\t1000\t0\t600\t{strand}\tx\t1000\t0\t560\t560\t600\t"
                          f"60\tcg:Z:{cg}\tqt:Z:focal")
                self.graph(record)
                evidence, = self.rows("evidence")
                self.assertEqual(evidence["legacy_state"], "EMPTY_SITE_CONFIRMED")
                self.assertEqual(evidence["projection_start"], pos)
                self.assertEqual(evidence["projection_end"], pos)
                self.graph(record.replace("\t60\t", "\t0\t"))
                evidence, = self.rows("evidence")
                self.assertEqual(evidence["claimable"], "false")

    def test_reject_invalid_tag_path_or_query(self):
        record = match()
        for invalid in (
                record.split("\tqt:")[0], match(te=""), match(te="reverse"),
                match(te="elsewhere"), match(start=201), match(end=239),
                record.replace("qt:Z:focal", "qt:i:2"),
                record + "\tqt:Z:focal", record + "\tqt:Z:other",
                record + "\tzz:i:1" * 128 + "\tqt:Z:other",
                record.replace("600=", "600M"), record.replace("600=", "200=400M"),
                record.replace("600=", "600M") + "\tcs:Z::600",
                record.replace("cg:Z:600=", "cs:Z::600"),
                record + "\tcg:Z:600=", record + "\tcs:Z::599"):
            with self.subTest(record=invalid):
                self.graph(invalid, reject=True)
        self.graph(record, "--inference", "legacy", reject=True)
        # Equal IDs on distinct contigs need not be adjacent in BED order.
        bed = self.d / "A.bed"
        bed.write_text(bed.read_text().replace("elsewhere", "focal"))
        self.graph(record, reject=True)

    def test_one_window_per_directed_te_target_across_files(self):
        changed = match(start=20)
        self.graph(match() + "\n" + changed, reject=True)
        (self.d / "second.paf").write_text(changed + "\n")
        self.graph(match(), extra="A\tB\tte-paf\tsecond.paf\n", reject=True)
        # The same TE can be queried against another target. Two distinct
        # query TEs can also share one alignment interval.
        with (self.d / "genomes.tsv").open("a") as stream:
            stream.write("C\tB.fa\tB.bed\n")
        self.graph(match() + "\n" + match(te="other"),
                   extra="A\tC\tte-paf\tsecond.paf\n")
        self.assertCountEqual(
            [(e["source_te_id"], e["target_genome_id"]) for e in self.rows("evidence")],
            [("focal", "B"), ("other", "B"), ("focal", "C")])

    def test_ordinary_paf_ignores_qt_and_coexists_with_supplement(self):
        unrelated_tag = match(te="nonexistent")
        self.graph(unrelated_tag, fmt="paf")
        self.assertCountEqual([r["source_te_id"] for r in self.rows("evidence")],
                              ["focal", "other", "reverse"])
        (self.d / "ordinary.paf").write_text(unrelated_tag + "\n")
        self.graph(match(start=20), extra="A\tB\tpaf\tordinary.paf\n")
        self.assertCountEqual([r["source_te_id"] for r in self.rows("evidence")],
                              ["focal", "focal", "other", "reverse"])

    def test_targeted_windows_do_not_supply_dna_anchors(self):
        (self.d / "A.bed").write_text(
            "x\t100\t140\tleft\t0\t+\tF\tDNA\n"
            "x\t400\t440\tcenter\t0\t+\tF\tDNA\n"
            "x\t720\t760\tright\t0\t+\tF\tDNA\n")
        (self.d / "body.paf").write_text(match(300, 600, "center") + "\n")
        anchors = match(40, 200, "left") + "\n" + match(650, 820, "right")
        for fmt in ("paf", "te-paf"):
            with self.subTest(fmt=fmt):
                self.graph(anchors, "--dna-synteny", fmt=fmt, extra="A\tB\tpaf\tbody.paf\n")
                edge, = self.rows("edges")
                for field in ("dna_left_group_id", "dna_right_group_id"):
                    self.assertEqual(edge[field] == ".", fmt == "te-paf")


if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
"""Regression tests for v2 state evidence through the public pair command."""

import csv
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


BIN = Path(os.environ.get("TEVOX_BIN", Path(__file__).parents[1] / "tevox")).resolve()


def pair(cigar, *, mode="v2", strand="+", mapq=60, annotation=(1, 10),
         options=(), extra="", cs="", gap=False, delta=False):
    """One source TE [100,150), flanked by 100 bases on each side.

    Specify operations in query-forward order. PAF stores the opposite order
    on the negative strand. Construct a target consistent with the operations.
    """
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MX=ID])", cigar)]
    assert sum(n for n, op in ops if op != "D") == 250
    if strand == "-":
        ops.reverse()
    match = "A" if strand == "+" else "T"
    seq = "".join(("C" if op in "XD" else match) * n for n, op in ops if op != "I")
    if gap:
        seq = seq[:95] + "N" * 10 + seq[105:]
    matches = sum(n for n, op in ops if op in "M=")
    block = sum(n for n, op in ops)
    cg = "".join(f"{n}{op}" for n, op in ops)
    paf = (f"chr1\t250\t0\t250\t{strand}\tchr1\t{len(seq)}\t0\t{len(seq)}\t"
           f"{matches}\t{block}\t{mapq}\tcg:Z:{cg}")
    if cs:
        paf += f"\tcs:Z:{cs}"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "A.fa").write_text(">chr1\n" + "A" * 250 + "\n")
        (root / "B.fa").write_text(f">chr1\n{seq}\n>chr2\n{seq}\n")
        (root / "A.bed").write_text("chr1\t100\t150\tsource\t0\t+\tF\tDNA\n")
        start, end = annotation
        (root / "B.bed").write_text(
            f"chr1\t{start}\t{end}\ttarget\t0\t{strand}\tF\tDNA\n")
        args = [BIN, "pair", "--inference", mode,
                "--genome-a", "A", "--fasta-a", "A.fa", "--te-a", "A.bed",
                "--genome-b", "B", "--fasta-b", "B.fa", "--te-b", "B.bed",
                "--output", "out", *options]
        if delta:
            assert cigar == "100M50I100M"
            (root / "input.delta").write_text(
                "B.fa A.fa\nNUCMER\n>chr1 chr1 200 250\n"
                "1 200 1 250 50 50 0\n-101\n" + "-1\n" * 49 + "0\n")
            args += ["--alignment", "input.delta", "--alignment-format", "delta"]
        else:
            (root / "input.paf").write_text(paf + "\n" + extra)
            args += ["--paf", "input.paf"]
        subprocess.run(args, check=True, cwd=tmp, stdout=subprocess.DEVNULL)

        def read(table):
            with (root / f"out.{table}.tsv").open(newline="") as src:
                return list(csv.DictReader(src, delimiter="\t"))

        decision, = [r for r in read("decisions") if r["source_te_id"] == "source"]
        evidence = read("evidence")
        primary, = [r for r in evidence if r["evidence_id"] == decision["winner_evidence_id"]]
        return decision, primary, evidence, read("candidates")


class StateTests(unittest.TestCase):
    def test_unannotated_presence_needs_body_identity(self):
        legacy, *_ = pair("100=50X100=", mode="legacy")
        self.assertEqual(legacy["legacy_state"], "PRESENT_UNANNOTATED")
        result, obs, *_ = pair("100=50X100=")
        self.assertEqual(obs["local_identity"], "0.800000")
        self.assertEqual(result["decision_code"], "TE_BODY_IDENTITY_INSUFFICIENT")
        self.assertEqual(result["biological_state"], "UNKNOWN")
        self.assertEqual(result["claimable"], "false")
        for cg in ("250=", "125=25X100="):
            self.assertEqual(pair(cg)[0]["legacy_state"], "PRESENT_UNANNOTATED")

    def test_complex_replacements_do_not_count_as_empty(self):
        for cg in ("100=20I50D30I100=", "100=50I50D100=", "100=50D50I100=",
                   "100=35I1D115=", "100=20I10=20I100="):
            for strand in "+-":
                with self.subTest(cigar=cg, strand=strand):
                    decision, *_ = pair(cg, strand=strand)
                    self.assertEqual(decision["biological_state"], "UNKNOWN")
                    self.assertEqual(decision["claimable"], "false")
                    self.assertEqual(decision["decision_code"],
                                     "DISPERSED_QUERY_INSERTIONS" if "10=" in cg
                                     else "EXCESS_TARGET_RESIDUE")
        legacy, *_ = pair("100=20I50D30I100=", mode="legacy")
        self.assertEqual(legacy["legacy_state"], "EMPTY_SITE_CONFIRMED")

    def test_empty_controls_and_exact_thresholds(self):
        for cg in ("100=50I100=", "100=20I30I100=", "100=35I115=",
                   "50X50=50I50=50X"):
            for strand in "+-":
                with self.subTest(cigar=cg, strand=strand):
                    decision, *_ = pair(cg, strand=strand)
                    self.assertEqual(decision["legacy_state"], "EMPTY_SITE_CONFIRMED")
                    self.assertEqual(decision["claimable"], "true")
        result, *_ = pair("100M50I100M", cs=":100+" + "a" * 50 + ":100")
        self.assertEqual(result["legacy_state"], "EMPTY_SITE_CONFIRMED")

    def test_missing_or_weak_evidence_cannot_claim_empty(self):
        for cg, kwargs, reason in (
            ("100X50I100=", {}, "FLANK_IDENTITY_BELOW_THRESHOLD"),
            ("100=50I100X", {}, "FLANK_IDENTITY_BELOW_THRESHOLD"),
            ("100M50I100M", {}, "FLANK_IDENTITY_MISSING"),
            ("100M50I100M", {"delta": True}, "FLANK_IDENTITY_MISSING"),
            ("100=50I100=", {"mapq": 255}, "MAPQ_MISSING"),
            ("100=50I100=", {"mapq": 19}, "MAPQ_BELOW_THRESHOLD"),
            ("100=50I100=", {"gap": True}, "TARGET_SEQUENCE_GAP"),
            ("100=50I100=", {"options": ["--flank", "101"]}, "SOURCE_CONTIG_EDGE"),
        ):
            with self.subTest(cigar=cg, reason=reason):
                decision, *_ = pair(cg, **kwargs)
                self.assertEqual(decision["decision_code"], reason)
                self.assertEqual(decision["claimable"], "false")

    def test_half_open_boundaries_across_checkpoint_and_reverse_view(self):
        # The left D run starts exactly at a 64-operation checkpoint.
        cg = "1=" * 63 + "37=10D20D50=15D100="
        for strand, interval in (("+", (130, 180)), ("-", (115, 165))):
            decision, primary, evidence, _ = pair(cg, annotation=interval, strand=strand)
            self.assertEqual(decision["legacy_state"], "PRESENT_ANNOTATED")
            self.assertEqual((int(primary["projection_start"]),
                              int(primary["projection_end"])), interval)
            reverse, = [r for r in evidence if r["origin"] == "DERIVED_REVERSE"]
            self.assertEqual(reverse["evidence_group_id"], primary["evidence_group_id"])
            self.assertEqual((reverse["projection_start"], reverse["projection_end"]),
                             ("100", "150"))
        self.assertEqual(pair(cg, mode="legacy")[1]["projection_start"], "100")

    def test_zero_overlap_never_selects_a_neighbor(self):
        for cg, expected in (("250=", "PRESENT_UNANNOTATED"),
                             ("100=50I100=", "EMPTY_SITE_CONFIRMED")):
            decision, obs, _, candidates = pair(
                cg, annotation=(50, 100), options=["--min-recip-overlap", "0"])
            self.assertEqual(obs["eligible_candidate_count"], "0")
            self.assertEqual(decision["legacy_state"], expected)
            self.assertTrue(candidates)
            for row in candidates:
                self.assertEqual(row["decision_code"], "ZERO_RECIPROCAL_OVERLAP")
                self.assertEqual(row["eligible"], "false")

    def test_single_candidate_cannot_be_a_tie(self):
        decision, *_ = pair("250=", annotation=(100, 140),
                            options=["--near-best-delta", "100"])
        self.assertEqual(decision["legacy_state"], "PRESENT_ANNOTATED")

    def test_uncallable_cannot_displace_valid_projection(self):
        # Missing MAPQ quality exceeds this valid record's renormalized quality.
        clipped = "chr1\t250\t20\t230\t+\tchr1\t200\t20\t180\t160\t210\t25\tcg:Z:80=50I80=\n"
        decision, primary, evidence, _ = pair("100=50I100=", mapq=255, extra=clipped)
        self.assertEqual(decision["legacy_state"], "EMPTY_SITE_CONFIRMED")
        self.assertEqual(decision["near_best_count"], "1")
        self.assertEqual(primary["mapq"], "25")
        rejected, = [r for r in evidence
                     if r["source_te_id"] == "source" and r["mapq"] == "."]
        self.assertEqual(rejected["near_best"], "false")
        self.assertEqual(rejected["decision_code"], "MAPQ_MISSING")
        competitor = "chr1\t250\t0\t250\t+\tchr2\t200\t0\t200\t200\t250\t60\tcg:Z:100=50I100=\n"
        ambiguous, *_ = pair("100=50I100=", extra=competitor)
        self.assertEqual(ambiguous["technical_state"], "AMBIGUOUS")
        self.assertEqual(ambiguous["near_best_count"], "2")
        self.assertEqual(ambiguous["claimable"], "false")


if __name__ == "__main__":
    if len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
        BIN = Path(sys.argv.pop(1)).resolve()
    unittest.main()

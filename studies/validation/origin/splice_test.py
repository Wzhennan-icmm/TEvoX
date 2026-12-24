"""Targeted tests for strand, split codons, RNA evidence, ambiguity and local transfer."""
import random
import unittest

import splice16 as s
from splice_models import derive


class TestSpliceContext(unittest.TestCase):
    def test_transcript_counts_are_not_percentages(self):
        self.assertEqual(s.evidence("100%25 coverage of the annotated genomic feature by RNAseq "
                                    "alignments%2C including 23 samples with support for all "
                                    "annotated introns"), ("23", "100"))
        self.assertEqual(s.evidence("23 samples with support for some annotated introns"), (".", "."))
        self.assertEqual(s.evidence("1 sample with support for all annotated introns"), ("1", "."))

    def test_phase(self):
        for n in range(3):
            plus = [(0, 60+n, 0), (110, 172, (-n) % 3)]
            minus = [(100, 160+n, 0), (1, 63, (-n) % 3)]
            self.assertEqual(s.cds_phase(plus, 60+n, 110, "+"), n)
            self.assertEqual(s.cds_phase(minus, 63, 100, "-"), n)
            self.assertEqual(s.cds_phase(minus, 64, 100, "-"), ".")
            self.assertEqual(s.cds_phase([(0, 60+n, 0), (110, 172, (1-n) % 3)], 60+n, 110, "+"), ".")
        frames = {("chr", "-"): [(20, 130, 1)]}
        self.assertTrue(s.continuous(frames, "chr", 69, "-", 2))
        self.assertFalse(s.continuous(frames, "chr", 68, "-", 2))

    def test_translate_join(self):
        intron = "GT" + "ACT" * 16 + "AAAAG"
        coding = "TTC" * 24
        for phase in (0, 1, 2):
            x = 36+phase
            dna = coding[:x] + intron + coding[x:]
            fwd = s.measurements(dna.encode(), x, x+len(intron), "+", phase)
            rev = s.measurements(s.rc(dna).encode(), 72-x, 72-x+len(intron), "-", phase)
            self.assertEqual(fwd, rev)
            self.assertEqual(fwd[:2], ("GT-AG", "F"*24))
        self.assertIsNone(s.measurements(b"A"*77, 1, 35, "+", 0))
        self.assertIsNone(s.measurements(b"N"*100, 40, 60, "+", 0))

    def test_local_transfer_independent_of_centre(self):
        rng = random.Random(3)
        seq = "".join(rng.choices("ACGT", k=200))
        self.assertEqual(s.transfer(seq, "N"*6+seq[:35]+"N"*145+seq[160:]+"N"*8), (-2, 0))
        self.assertIsNone(s.transfer("A"*200, "A"*216))

    def test_competing_or_missing_carrier(self):
        base = dict(locus_id="L", genome="yakGCF", phase="2", offset="0", orientation="-")
        other = dict(base, genome="ereGCF")
        self.assertEqual(s.frame_map([base]), {})
        self.assertEqual(s.frame_map([base, other]), {"L": (0, 2, "-")})
        self.assertEqual(s.frame_map([base, other, dict(other, phase="1")]), {})

    def test_coding_score_needs_both_carriers_and_both_sides(self):
        r = dict(spliced_stops="0", yak_left="12", yak_right="10", ere_left="12", ere_right="9",
                 genome="z", gap="56", prior="?", motif="GT-AG", role="outer",
                 retained_stops="0", unspliced_frameshift="1")
        self.assertEqual(s.support(r), "SPLICE_LIKE")
        self.assertEqual(s.support(dict(r, motif="AA-AG")), "NO_MOTIF")
        self.assertFalse(s.compatible(dict(r, ere_right="5")))
        self.assertFalse(s.compatible(dict(r, spliced_stops="1")))
        self.assertEqual(s.support(dict(r, gap="0")), "POSSIBLE_JOIN")
        self.assertEqual(s.support(dict(r, gap="0", prior="J", genome="dm6", dm6_CDS="0")),
                         "NO_CONTINUOUS_CDS")

    def test_rna_evidence_must_match_cds_and_exon(self):
        def line(name, a, b, attrs):
            return f"c\t.\t{name}\t{a}\t{b}\t.\t-\t.\t{attrs}\n"
        rows = [line("mRNA", 1, 230, "ID=t;model_evidence=3 samples with support for all annotated introns")]
        for kind in ("CDS", "exon"):
            rows += [line(kind, a, b, "Parent=t;protein_id=p") for a, b in [(131, 230), (1, 80)]]
        loci = [dict(contig="c", strand="-", proteins="p", locus_id="L", species="g", start="80", end="130")]
        self.assertEqual(list(derive(rows, loci))[0][-2], "3")
        self.assertEqual(list(derive(rows[:-1], loci)), [])
        self.assertEqual(list(derive(rows, [dict(loci[0], end="129")])), [])


if __name__ == "__main__":
    unittest.main()

"""Conservative TE fragment joins and negative controls, independent of the fly data."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "tevox_fragments.py"
HEADER = ("genome_id\tmember_id\tinsertion_id\tconsensus_start\tconsensus_end\t"
          "consensus_length\tid_status\n")


class FragmentTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="tevox fragments ")
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)
        self.d.joinpath("samples.tsv").write_text(
            "genome_id\tfasta\tte_annotation\tmax_locus_copies\nA\ta.fa\ta.bed\t2\n")
        self.d.joinpath("a.fa").write_text(">x\n" + "a"*400 + "\n>y\n" + "G"*400 + "\n")
        self.bed = self.d / "a.bed"
        self.metadata = self.d / "coords.tsv"
        self.bed.write_text("x\t20\t100\ta\t0\t+\tF\tDNA\nx\t110\t190\tb\t0\t+\tF\tDNA\n")
        self.metadata.write_text(HEADER + "A\ta\t77\t10\t90\t500\tfull\n"
                                 "A\tb\t77\t100\t180\t500\tfull\n")

    def invoke(self, name="out", success=True):
        result = subprocess.run(
            [sys.executable, "-B", str(SCRIPT), "--manifest", "samples.tsv",
             "--metadata", self.metadata.name, "--output", name],
            cwd=self.d, text=True, capture_output=True)
        self.assertEqual(success, result.returncode == 0, result.stderr)
        if not success:
            self.assertFalse((self.d / name / "genomes.tsv").exists())
            return
        with (self.d / name / "members.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), len({(r["genome_id"], r["member_id"]) for r in rows}))
        return {r["member_id"]: r["merged_id"] for r in rows if r["genome_id"] == "A"}

    def test_both_strands_chain_and_audit(self):
        self.bed.write_text(self.bed.read_text() +
                            "y\t250\t330\tm3\t0\t-\tR\tLINE\n"
                            "y\t150\t230\tm2\t0\t-\tR\tLINE\n"
                            "y\t50\t130\tm1\t0\t-\tR\tLINE\n")
        self.metadata.write_text(self.metadata.read_text() +
                                 "A\tm2\t77\t110\t190\t500\tfull\n"
                                 "A\tm3\t77\t10\t90\t500\tfull\n"
                                 "A\tm1\t77\t210\t290\t500\tfull\n")
        self.assertEqual(self.invoke(), {"a": "a.merged", "b": "a.merged",
                                         "m1": "m1.merged", "m2": "m1.merged", "m3": "m1.merged"})
        self.assertEqual((self.d / "out/A.bed").read_text(),
                         "x\t20\t190\ta.merged\t0\t+\tF\tDNA\n"
                         "y\t50\t330\tm1.merged\t0\t-\tR\tLINE\n")
        manifest = (self.d / "out/genomes.tsv").read_text().splitlines()
        self.assertEqual(manifest[1].split("\t"), ["A", str(self.d.resolve() / "a.fa"), "A.bed", "2"])
        stats = json.loads((self.d / "out/summary.json").read_text())["genomes"]["A"]
        self.assertEqual(stats["joined_boundaries"], 3)
        self.assertEqual(stats["group_sizes"], {"2": 1, "3": 1})

    def test_tandems_nested_repeats_and_overlaps_stay_separate(self):
        original = self.bed.read_text()
        for case, bed in {
            "opposite": original.replace("b\t0\t+", "b\t0\t-"),
            "unknown": original.replace("\t+\t", "\t.\t"),
            "family": original.replace("\tF\t", "\tG\t", 1),
            "class": original.replace("DNA", "LTR", 1),
            "contig": original.replace("x\t110", "y\t110"),
            "overlap": original.replace("110\t190", "90\t170"),
            "distance": original.replace("110\t190", "220\t300"),
            "nested": original + "x\t101\t109\tn\t0\t+\tN\tDNA\n",
            "enclosed": original + "x\t1\t260\tn\t0\t+\tN\tDNA\n",
            "boundary": original + "x\t189\t201\tn\t0\t+\tN\tDNA\n",
        }.items():
            with self.subTest(case=case):
                self.bed.write_text(bed)
                members = self.invoke(case)
                self.assertEqual(len(members), len(bed.splitlines()))
                self.assertTrue(all(k == v for k, v in members.items()))

    def test_repeat_identity_and_consensus_controls(self):
        for name, match in {
            "tandem_reset": "77\t10\t90\t500\tfull",
            "repeat_overlap": "77\t89\t169\t500\tfull",
            "different_model_length": "77\t100\t180\t501\tfull",
            "another_insertion": "78\t100\t180\t500\tfull",
            "missing": ".\t.\t.\t.\tmissing",
            "gap_difference": "77\t170\t250\t500\tfull",
            "short": "77\t100\t110\t500\tfull",
            "weak_id": "77\t120\t200\t500\ttruncated",
        }.items():
            with self.subTest(name=name):
                self.metadata.write_text(HEADER + "A\ta\t77\t10\t90\t500\tfull\n"
                                         f"A\tb\t{match}\n")
                self.assertEqual(self.invoke(name), {"a": "a", "b": "b"})

    def test_truncated_ids_accept_continuous_consensus_only_with_local_support(self):
        self.metadata.write_text(HEADER + "A\ta\t7\t10\t90\t500\ttruncated\n"
                                 "A\tb\t7\t90\t170\t500\ttruncated\n")
        self.bed.write_text(self.bed.read_text().replace("110\t190", "138\t218"))
        self.assertEqual(self.invoke(), {"a": "a.merged", "b": "a.merged"})
        (self.d / "a.fa").write_text(">x\n" + "A"*110 + "\nN\n" + "C"*200 + "\n")
        self.assertEqual(self.invoke("gap"), {"a": "a", "b": "b"})

    def test_sparse_metadata_and_independent_genomes(self):
        with (self.d / "samples.tsv").open("a") as f:
            f.write("B\ta.fa\ta.bed\t1\n")
        self.metadata.write_text(self.metadata.read_text() + "B\ta\t77\t10\t90\t500\tfull\n")
        self.invoke()
        self.assertEqual((self.d / "out/B.bed").read_text(), self.bed.read_text())
        self.assertIn("a.merged", (self.d / "out/A.bed").read_text())

    def test_invalid_metadata_and_bad_coordinates_are_errors(self):
        original = self.metadata.read_text()
        for name, text in {
            "duplicate": original + original.splitlines()[1] + "\n",
            "absent": original.replace("A\tb", "A\tmissing"),
            "outside": original.replace("100\t180", "400\t510"),
            "backwards": original.replace("100\t180", "180\t100"),
            "bad_status": original.replace("full", "unknown"),
            "wrong_genome": original.replace("A\tb", "C\tb"),
        }.items():
            with self.subTest(name=name):
                self.metadata.write_text(text)
                self.invoke(name, success=False)
        self.metadata.write_text(original)
        self.bed.write_text(self.bed.read_text().replace("110\t190", "110\t450"))
        self.invoke("fasta", success=False)


if __name__ == "__main__":
    unittest.main()

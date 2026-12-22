"""Check frozen bindings and run rejection without requiring large genomes."""
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import external_v2 as external


class ExternalTests(unittest.TestCase):
    def test_frozen_pairs_and_labels(self):
        for species, expected_total, n in (("human", 9189437, 42), ("mouse", 6295781, 10)):
            genomes, _, total = external.reference(species)
            self.assertEqual(len(genomes), 2)
            self.assertEqual(total, expected_total)
            labels = external.frozen(external.PAIRS[species][2])
            records = (labels.read_text().splitlines()[1:] if species == "human"
                       else json.loads(labels.read_text())["truth"])
            self.assertEqual(len(records), n)

    def test_prefix_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / "test"
            genomes, inputs, expected = [], [], {}

            def source(role, name):
                path = root / name
                path.write_text(name)
                digest = external.checksum(path)
                inputs.append({"role": role, "path": str(path), "sha256": digest})
                return digest

            for genome in ("A", "B"):
                fa = source("assembly", genome + ".fa")
                bed = source("te_annotation", genome + ".bed")
                expected[genome] = {"assembly": fa, "te_annotation": bed}
                genomes.append({"genome_id": genome, "fasta": inputs[-2]["path"],
                                "fasta_sha256": fa, "te_annotation": inputs[-1]["path"],
                                "te_annotation_sha256": bed})
            paf = source("alignment", "input.paf")
            marker = {"software": "TEvoX", "config": {"inference": "v2"},
                      "schema_version": "1.3.0", "counts": {"decisions": 1},
                      "genomes": genomes, "input_files": inputs, "outputs": ["decisions.tsv.gz"]}
            (root / "test.run.json").write_text(json.dumps(marker))
            table = root / "test.decisions.tsv.gz"
            table.write_bytes(gzip.compress(b"schema_version\tid\n1.3.0\trow\n"))
            with patch.object(external, "reference", return_value=(expected, paf, 1)):
                self.assertEqual(external.verify(prefix, "v2", "test", {})[1], table)
                with self.assertRaisesRegex(ValueError, "expected legacy"):
                    external.verify(prefix, "legacy", "test", {})
                table.write_bytes(gzip.compress(b"schema_version\tid\n"))
                with self.assertRaisesRegex(ValueError, "truncated"):
                    external.verify(prefix, "v2", "test", {})
                (root / "input.paf").write_text("different alignment")
                with self.assertRaisesRegex(ValueError, "changed input"):
                    external.verify(prefix, "v2", "test", {})


if __name__ == "__main__":
    unittest.main()

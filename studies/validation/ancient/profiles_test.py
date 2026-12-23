"""Checks for profile identity, conservative thresholds and the indel veto."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from profiles import BLOCK, MANIFEST, check_models, overlap, passes, read
from profiles_mask import evaluate, longest_first


class ProfileTests(unittest.TestCase):
    def test_manifest_and_exclusions(self):
        records = read(MANIFEST)
        self.assertEqual(len({r["accession"] for r in records}), 394)
        self.assertEqual({r["name"] for r in records if BLOCK.search(r["name"])},
                         {"DNAREP1_DM", "TART-A", "TART-B1"})
        for alias in ("DINE-1", "INE_1", "TART_DV", "DNA.REP1_DM"):
            self.assertRegex(alias, BLOCK)
        self.assertNotRegex("LmeSINE1c", BLOCK)

    def test_corrupt_or_missing_profile(self):
        body = b"HMMER3\n//\n"
        expected = [{"sha256": hashlib.sha256(body).hexdigest(), "accession": "DF1"}]
        check_models(body, expected)
        for data in (body.lower(), body[:-1], body * 2):
            with self.assertRaises(ValueError):
                check_models(data, expected)

    def test_ga_coverage_and_multiplicity(self):
        models = {i: {"ga": "20"} for i in range(394)}
        h = dict(accession=0, start=75, end=16, length=100, bits=20, e=6e-5)
        self.assertTrue(passes(h, models))
        for change in (dict(bits=19), dict(end=17), dict(e=7e-5)):
            self.assertFalse(passes({**h, **change}, models))
        models[0]["ga"] = "-"
        self.assertFalse(passes(h, models))

    def test_common_window(self):
        group = [dict(hmm_start=10, hmm_end=29), dict(hmm_start=20, hmm_end=39)]
        self.assertTrue(overlap(group))
        group.append(dict(hmm_start=21, hmm_end=40))
        self.assertFalse(overlap(group))

    def test_whole_locus_veto(self):
        with TemporaryDirectory() as name:
            root = Path(name)
            path = root / "queries.fa"
            path.write_text(">S1.Dyak\nAC\n>S1.Dere\nACT\n>S2.Dere\nACGT\n")
            q = longest_first(path, root / "reordered.fa")
            self.assertEqual(q.read_text().splitlines()[0], ">S2.Dere")
            (root / "short.tbl").write_text(
                "S1.Dyak - TART-A DF1 1 2 1 2 1 2 2 + 0.01 3 0 -\n# [ok]\n")
            summary = evaluate(root, root, path, "short", {"DF1": {"name": "TART-A"}})
            self.assertEqual((summary["targets"], summary["loci"], summary["masked_loci"]),
                             (3, 2, 1))


if __name__ == "__main__":
    unittest.main()

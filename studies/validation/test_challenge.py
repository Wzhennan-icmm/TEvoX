import csv
import tempfile
import unittest
from pathlib import Path

from challenge import (FIELDS, LOCKS, acceptance, benchmark, compare, generate,
                       inventory, lock_id, state_metrics)


class ChallengeTests(unittest.TestCase):
    def test_frozen_inputs_and_truth(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = generate(root, "development")
            self.assertEqual(len(cases), 13)
            self.assertEqual(lock_id(inventory(root)), LOCKS["development"])
            for name in cases:
                with (root / name / "members.tsv").open() as f:
                    nodes = [(r["genome_id"], r["te_id"]) for r in csv.DictReader(f, delimiter="\t")]
                emitted = []
                for genome in ("O", "P"):
                    with (root / name / (genome + ".bed")).open() as f:
                        emitted.extend((genome, row[3]) for row in csv.reader(f, delimiter="\t"))
                self.assertCountEqual(nodes, emitted)
                self.assertEqual(len(nodes), len(set(nodes)))
            path = root / "b00_c2" / "members.tsv"
            path.write_text(path.read_text() + "\n")
            self.assertNotEqual(lock_id(inventory(root)), LOCKS["development"])

    def test_truth_universe_and_missed_members(self):
        truth = {("a", "1"): "x", ("b", "2"): "x", ("b", "3"): "y"}
        prediction = {("a", "1"): "z", ("b", "3"): "z"}
        m = benchmark.clustering_metrics(truth, prediction, True)
        self.assertEqual(m["truth_member_prediction_coverage"], 2 / 3)
        self.assertEqual(m["b_cubed_recall"], .5)
        self.assertEqual(m["b_cubed_precision"], 1 / 3)
        self.assertEqual(m["true_positive_pairs"], 0)
        self.assertEqual(m["predicted_pairs"], 1)
        self.assertEqual(m["truth_pairs"], 1)

    def test_pairing_and_precision_gate(self):
        def record(f, p):
            result = dict.fromkeys(FIELDS, 1.)
            result.update(b_cubed_f1=f, pairwise_precision=p)
            return result
        a = [record(.3, 1), record(.5, 1)]
        b = [record(.6, .9), record(.8, .9)]
        diffs = compare(a, b)
        self.assertAlmostEqual(diffs["b_cubed_f1"]["relative_error_reduction"], .5)
        for bound in diffs["b_cubed_f1"]["delta_ci95"]:
            self.assertAlmostEqual(bound, .3)
        checks = acceptance({"primary": diffs})
        self.assertTrue(checks["error_reduction"])
        self.assertFalse(checks["pairwise_precision"])
        with self.assertRaises(ValueError):
            compare(a, b[:1])

    def test_missing_decision_and_unsupported_claim(self):
        labels = [dict(source_genome_id="O", source_te_id=str(i), target_genome_id="P",
                       stratum=str(i), expected=state)
                  for i, state in enumerate(("PRESENT", "ABSTAIN", "EMPTY"))]
        observed = [dict(label, claimable="true", annotation_state="NOT_APPLICABLE",
                         biological_state="EMPTY") for label in labels[:2]]
        result = state_metrics(labels, observed)
        self.assertEqual(result["state_coverage"], .5)
        self.assertEqual(result["state_accuracy"], 0.)
        self.assertEqual(result["empty_recall"], 0.)
        self.assertEqual(result["false_empty_claims"], 1)
        self.assertEqual(result["unsafe_claims"], 1)
        self.assertEqual(result["state_controls"]["2"], ["EMPTY", "MISSING"])
        with self.assertRaisesRegex(ValueError, "duplicate decision"):
            state_metrics(labels, observed * 2)


if __name__ == "__main__":
    unittest.main()

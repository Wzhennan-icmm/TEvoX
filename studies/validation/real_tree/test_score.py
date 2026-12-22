import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from score import score


class ScoreTests(unittest.TestCase):
    reference = '(calJac4,((rheMac10,papAnu4),(ponAbe3,(gorGor6,(hg38,panTro6)))));'

    def test_reroot_and_support(self):
        newick = ('[&U] ((hg38:0.1,panTro6:2e-4)99.5:0, gorGor6, '
                  '(ponAbe3,(calJac4,(papAnu4,rheMac10)78[comment])86.1)95);')
        report = score(self.reference, newick)
        self.assertEqual(report['true_positive'], 4)
        self.assertEqual(report['rf_distance'], 0)
        self.assertEqual(report['quartets']['matched'], 35)
        self.assertEqual(report['resolution'], 1)

    def test_pruning_and_quotes(self):
        report = score(self.reference, "((ponAbe3,gorGor6),(panTro6,'hg38'));")
        self.assertEqual(report['reference_splits'], 1)
        self.assertEqual(report['precision'], 1)
        self.assertEqual(len(report['excluded_reference_taxa']), 3)
        quoted = "(('A, a','B''b'),(C,D));"
        self.assertEqual(score(quoted, quoted)['taxa'], ['A, a', "B'b", 'C', 'D'])

    def test_conflict_and_missing(self):
        report = score('((A,B),(C,D));', '(A,D,(B,C));')
        self.assertEqual(report['rf_distance'], 2)
        self.assertEqual(report['rf_normalized'], 1)
        self.assertEqual(report['false_positive'], 1)
        self.assertEqual(len(report['conflicting_sides']), 1)
        self.assertEqual(report['quartets']['conflicting'], 1)
        report = score('((A,B),C,(D,E));', '(A,B,C,(E,D));')
        self.assertEqual(report['precision'], 1)
        self.assertEqual(report['recall'], .5)
        self.assertEqual(report['resolution'], .5)
        self.assertEqual(report['rf_distance'], 1)
        self.assertEqual(report['quartets']['matched'], 3)
        self.assertEqual(report['quartets']['unresolved'], 2)

    def test_reference_polytomy(self):
        report = score('(A,B,C,D);', '((A,B),C,D);')
        self.assertIsNone(report['recall'])
        self.assertEqual(len(report['compatible_extra_sides']), 1)
        self.assertEqual(report['quartets']['reference_only_unresolved'], 1)
        self.assertEqual(len(report['conflicting_sides']), 0)

    def test_invalid(self):
        for tree in ['(A,B,C,A);', '(A,B,C,Z);', '(A,B,C);', '(A,B,C,D)',
                     '(A,,B,C,D);', '(A,B,C,D);(A,B,C,D);', '(A,B,C,D:NaN);']:
            with self.assertRaises(ValueError):
                score('(A,B,C,D);', tree)
        for taxa in ['A,B,C,D,', 'A,B,C,A']:
            with self.assertRaises(ValueError):
                score('(A,B,C,D);', taxa=taxa)

    def test_empty_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / 'result.json'
            cmd = [sys.executable, str(Path(__file__).with_name('score.py')),
                   '--reference', self.reference, '--taxa', 'hg38,panTro6,gorGor6,ponAbe3',
                   '--output', str(output)]
            subprocess.run(cmd, check=True)
            report = json.loads(output.read_text())
            self.assertIsNone(report['precision'])
            self.assertEqual(report['recall'], 0)
            self.assertEqual(report['rf_distance'], 1)
            self.assertEqual(report['quartets']['unresolved'], 1)


if __name__ == '__main__':
    unittest.main()

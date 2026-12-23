"""Check the development windows and scorer without running any TE classifier."""
from collections import Counter
import csv
import hashlib
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


spec = importlib.util.spec_from_file_location('junction_challenge', Path(__file__).with_name('challenge.py'))
ch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ch)


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


class Challenge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.data = cls.root/'dev'
        ch.generate('dev', cls.data)
        cls.cases = read_rows(cls.data/'cases.tsv')
        cls.truth = read_rows(cls.data/'truth.tsv')

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def predictions(self, rows):
        path = self.root/(self._testMethodName+'.tsv')
        ch.table(path, ('case_id', 'cut'), rows)
        return path

    def test_partition(self):
        files = [self.data/name for name in ('cases.tsv', 'truth.tsv')]
        self.assertEqual(tuple(hashlib.sha256(f.read_bytes()).hexdigest() for f in files),
                         ch.LOCKS['dev'])
        self.assertEqual(len(set(ch.LOCKS.values())), 2)
        self.assertEqual(len(self.cases), 210)
        self.assertEqual(len({r['case_id'] for r in self.cases}), 210)
        self.assertEqual([r['case_id'] for r in self.cases], [r['case_id'] for r in self.truth])
        self.assertEqual(Counter((r['scenario'], int(r['divergence'])) for r in self.truth),
                         {(s, d): 5 for s in ch.EMPTY + ch.UNSAFE for d in (18, 26, 33)})
        self.assertEqual(Counter(r['truth'] for r in self.truth), {'EMPTY': 90, 'ABSTAIN': 120})
        self.assertEqual(set(self.cases[0]), {'case_id', 'source', 'te_start', 'te_end',
                                             'target', 'predicted', 'left_cut', 'right_cut'})

    def test_bounds_and_controls(self):
        for case, truth in zip(self.cases, self.truth):
            source, target = case['source'], case['target']
            a, b = int(case['te_start']), int(case['te_end'])
            self.assertEqual((a, len(source)-b), (1000, 1000))
            self.assertIn(b-a, {76, 103, 142, 205, 299, 475})
            self.assertLessEqual(set(source), set('ACGT'))
            self.assertLessEqual(set(target), set('ACGTN'))
            lc, rc = int(case['left_cut']), int(case['right_cut'])
            self.assertTrue(0 <= min(lc, rc) <= max(lc, rc) <= len(target))
            self.assertEqual(int(case['predicted']), (lc+rc)//2)
            s = truth['scenario']
            self.assertEqual(s == 'gap', 'N' in target)
            self.assertEqual(s == 'truncation', len(target) < 2000)
            if s == 'duplication':
                # The two candidate junctions duplicate at least 86 bp per flank.
                words = [target[i:i+172] for i in range(len(target)-171)]
                self.assertLess(len(set(words)), len(words))
            if s in ch.UNSAFE:
                self.assertEqual((truth['truth'], truth['lo'], truth['hi']), ('ABSTAIN', '.', '.'))
                continue
            lo, hi = int(truth['lo']), int(truth['hi'])
            self.assertTrue(0 < lo <= hi < len(target))
            if s in {'tsd', 'drift_tsd'}:
                length = hi-lo
                self.assertIn(length, (2, 4, 5, 8, 9, 12))
                self.assertEqual(source[a-length:a], source[b:b+length])
                self.assertEqual(sum(u != v for u, v in zip(source[b:b+length], target[lo:hi])),
                                 round(length * int(truth['divergence'])/100))
            else:
                self.assertEqual(hi, lo)
            if s == 'empty':
                # In the substitution-only control, the full shared intervals align ungapped.
                length = min(1000, lo, len(target)-hi)
                near = source[a-length:a]+source[b:b+length]
                pairs = target[lo-length:lo]+target[hi:hi+length]
                observed = sum(x != y for x, y in zip(near, pairs))
                self.assertLess(abs(observed/(2*length)-int(truth['divergence'])/100), .025)
            if s.startswith('drift'):
                self.assertGreater(ch.delta(truth, int(case['predicted'])), 0)

    def test_span_formula(self):
        def residual(span, size):
            return ch.span_only(dict(te_start=30, te_end=30+size, left_cut=80,
                                     right_cut=80+span, predicted=(160+span)//2))

        self.assertEqual(residual(-12, 400), 74)
        self.assertEqual(residual(12, 120), 86)
        self.assertIsNone(residual(13, 400))
        self.assertIsNone(residual(12, 119))
        self.assertIsNone(residual(-8, 76))

    def test_scoring(self):
        one = dict(truth='EMPTY', lo=80, hi=85)
        other = dict(truth='ABSTAIN', lo='.', hi='.')
        scores = ch.statistics([(one, 80), (one, 85), (one, 70), (one, 96), (one, None),
                                (other, None), (other, 80)])
        self.assertEqual((scores['tp'], scores['fp'], scores['fn']), (3, 2, 2))
        self.assertEqual((scores['exact'], scores['wrong_cut'], scores['false_empty']), (2, 1, 1))
        self.assertEqual((scores['error_bp_p50'], scores['error_bp_p95']), (0, 11))
        self.assertEqual((scores['precision'], scores['recall'], scores['f1']), (.6, .6, .6))
        self.assertIsNone(ch.statistics([(one, None)])['precision'])
        self.assertIsNone(ch.statistics([(other, 80)])['recall'])

    def test_score_oracle_by_id(self):
        # Exercise TSV joins and the scoring boundary with deterministic truth-only answers.
        pred = self.predictions(((r['case_id'], r['hi']) for r in reversed(self.truth)))
        scores = ch.score(self.data, pred)
        self.assertEqual(scores['predictions']['overall']['exact'], 90)
        self.assertEqual(scores['predictions']['overall']['f1'], 1)
        self.assertEqual(scores['predictions']['errors'], [])
        self.assertEqual(scores['span_and_predictions']['overall']['false_empty'], 0)
        self.assertEqual(scores['span_only']['overall']['called'], 139)

    def test_invalid_input(self):
        for invalid in ('-1', '9999', '', '1e1', '1.0', 'NA'):
            with self.assertRaises(ValueError):
                ch.parse_cut(invalid, 2000)
        pred = self.predictions([(self.cases[0]['case_id'], '.')])
        with self.assertRaises(ValueError):
            ch.score(self.data, pred)
        with pred.open('a') as f:
            f.write(self.cases[0]['case_id']+'\t42\n')
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            ch.score(self.data, pred)
        with self.assertRaisesRegex(ValueError, 'frozen'):
            ch.verify('dev', dict(cases_sha256='0'*64, truth_sha256=ch.LOCKS['dev'][1]))


if __name__ == '__main__':
    unittest.main()

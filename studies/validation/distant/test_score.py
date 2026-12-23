"""Small independent checks for the distant-state scorer."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from score import score


ANN = 'PRESENT_ANNOTATED'
UNANN = 'PRESENT_UNANNOTATED'
EMPTY = 'EMPTY_SITE_CONFIRMED'


class DistantScores(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.truth = root / 'truth.tsv'
        self.states = root / 'states.tsv'
        self.truth_rows = [['a_id', 'b_id', 'case', 'expected', 'divergence',
                            'b_contig', 'b_start', 'b_end']]
        self.predictions = [['locus_id', 'genome_id', 'state', 'claimable', 'member_ids',
                             'contig', 'start', 'end', 'copy_count']]

    def add(self, i, expected, state, start=100, end=100, chrom='chr1',
            ids='.', case='test', divergence=15, claim=True):
        self.truth_rows.append([f'a{i}', f'b{i}' if expected == ANN else '.',
                                case, expected, divergence, 'chr1', 100,
                                100 if expected == EMPTY else 200])
        if state == 'missing_source':
            return
        key = f'test-{100-i}'
        self.predictions.append([key, 'A', ANN, 'true', f'a{i}', 'src', 30, 130, 1])
        if state == 'missing_target':
            return
        self.predictions.append([key, 'B', state, str(claim).lower(), ids, chrom,
                                 start, end, 0 if ids == '.' else len(ids.split(','))])

    def write(self):
        for path, rows in [(self.truth, self.truth_rows), (self.states, self.predictions)]:
            with path.open('w', newline='') as f:
                csv.writer(f, delimiter='\t').writerows(rows)

    def result(self):
        self.write()
        return score(self.truth, self.states)

    def test_boundaries_and_wrong_contig(self):
        self.add(1, EMPTY, EMPTY, 90, 110)
        self.add(2, EMPTY, EMPTY, 89, 110)
        self.add(3, EMPTY, EMPTY, 99, 111)
        self.add(4, EMPTY, EMPTY, 100, 100, chrom='wrong')
        r = self.result()
        s = r['overall']
        self.assertEqual(s['empty'], dict(tp=1, fp=3, fn=3, truth=4, called=4,
                                          precision=.25, recall=.25))
        self.assertEqual(s['wrong_copy'], 1)
        self.assertEqual(s['wrong_position'], 2)
        self.assertEqual({e['a_id'] for e in r['errors']}, {'a2', 'a3', 'a4'})

    def test_reciprocal_overlap(self):
        self.add(1, UNANN, UNANN, 130, 230)  # exactly .7 both ways
        self.add(2, UNANN, UNANN, 130, 231)  # .7 of truth, less of projection
        self.add(3, UNANN, UNANN, 131, 200)  # complete projection, misses truth
        self.add(4, UNANN, UNANN, 100, 200, chrom='dup')
        r = self.result()['overall']
        self.assertEqual((r['unannotated']['tp'], r['unannotated']['fp'],
                          r['unannotated']['fn']), (1, 3, 3))
        self.assertEqual((r['wrong_copy'], r['wrong_position']), (1, 2))

    def test_link_identity_and_extra_copies(self):
        self.add(1, ANN, ANN, ids='b1,extra')
        self.add(2, ANN, ANN, ids='wrong')
        self.add(3, ANN, UNANN, 100, 200)
        self.add(4, UNANN, ANN, ids='b3')
        r = self.result()['overall']
        self.assertEqual(r['annotated'], dict(tp=1, fp=3, fn=2, called=4, truth=3,
                                              precision=.25, recall=1/3))
        self.assertEqual((r['wrong_copy'], r['wrong_links']), (2, 3))
        self.assertEqual((r['unannotated']['tp'], r['unannotated']['fp'],
                          r['unannotated']['fn']), (0, 1, 1))

    def test_multiple_direct_sources_and_target_only_locus(self):
        self.add(1, ANN, ANN, ids='b1')
        self.add(2, ANN, 'missing_source')
        self.predictions[1][4] = 'a1,a2'
        self.predictions[1][-1] = 2
        self.predictions.extend([
            ['only-b', 'A', UNANN, 'true', '.', 'chr', 50, 150, 0],
            ['only-b', 'B', ANN, 'true', 'b2', 'chr', 50, 150, 1]])
        r = self.result()['overall']
        self.assertEqual((r['n'], r['annotated']['tp'], r['annotated']['fp'],
                          r['annotated']['fn']), (2, 1, 1, 1))

    def test_traps_abstentions_and_strata(self):
        self.add(1, 'UNKNOWN', EMPTY, case='fragment')
        self.add(2, 'UNKNOWN', UNANN, 100, 200, case='replacement')
        self.add(3, 'UNKNOWN', ANN, ids='bait', case='decoy')
        self.add(4, 'UNKNOWN', 'STRUCTURAL_ALTERNATIVE', case='fragment')
        self.add(5, 'UNKNOWN', 'UNCALLABLE', claim=False, case='fragment')
        self.add(6, EMPTY, 'missing_source', case='empty', divergence=25)
        self.add(7, EMPTY, 'missing_target', case='empty', divergence=25)
        self.add(8, EMPTY, EMPTY, claim=False, case='empty', divergence=25)
        r = self.result()
        s = r['overall']
        self.assertEqual(s['traps'], dict(n=5, fp=3, rate=.6, empty=1, annotated=1,
                                          unannotated=1))
        self.assertEqual((s['missing_a'], s['missing_b'], s['abstentions']), (1, 1, 5))
        self.assertEqual(r['by_case']['fragment']['traps']['rate'], 1/3)
        self.assertEqual(r['by_divergence_case']['25']['empty']['empty']['fn'], 3)
        self.assertIsNone(r['by_divergence']['25']['empty']['precision'])
        self.assertIsNone(r['by_divergence']['15']['annotated']['recall'])

    def test_duplicate_or_unknown_member(self):
        self.add(1, ANN, ANN, ids='b1')
        self.predictions.append(self.predictions[-1])
        with self.assertRaises(ValueError):
            self.result()
        self.predictions.pop()
        self.predictions[1][4] = 'foreign'
        with self.assertRaises(ValueError):
            self.result()

    def test_cli_reordering_and_gzip(self):
        self.add(1, ANN, ANN, ids='b1')
        self.add(2, EMPTY, EMPTY)
        self.predictions[1:] = reversed(self.predictions[1:])
        self.write()
        gz = self.states.with_suffix('.tsv.gz')
        gz.write_bytes(gzip.compress(self.states.read_bytes()))
        result = gz.with_name('result.json')
        subprocess.run([sys.executable, str(Path(__file__).with_name('score.py')),
                        '--truth', self.truth, '--states', gz, '--output', result], check=True)
        s = json.loads(result.read_text())['overall']
        self.assertEqual(s['all']['tp'], 2)
        self.assertEqual(s['all']['precision'], 1)
        self.assertIsNone(s['traps']['rate'])


if __name__ == '__main__':
    unittest.main()

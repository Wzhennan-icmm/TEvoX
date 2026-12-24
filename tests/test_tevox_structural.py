"""Directional geometry, lineage support, local repeats and anonymous replay."""
from pathlib import Path
import random
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_structural as st


class Structural(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.seq = ''.join(random.Random(317).choices('ACGT', k=480))
        self.rows, self.anchors = [], []
        for i, role in enumerate(['pivot', 'near', 'external', 'external', 'masked']):
            strand = '-' if i == 3 else '+'
            self.rows.append(['L', i, i, role, 'chr', 1000, strand, 240, 'OPEN', self.seq])
            for side, a, b in [('left', 30, 180), ('right', 300, 450), ('outer', 500, 700)]:
                if strand == '-':
                    a, b = 480-b, 480-a
                self.anchors.append(['L', i, side, 'chr', a+1000, b+1000, strand, 'RETURN'])

    def execute(self, live=False):
        w, a, d = self.root/'w', self.root/'a', self.root/'out'
        st.write(w, st.WINDOWS, self.rows)
        st.write(a, st.ANCHORS, self.anchors)
        if live:
            st.run(w, a, d, 120)
        else:
            h = {i: [(0, 0, True, self.seq, r[-1])] for i, r in enumerate(self.rows)}
            with patch.object(st, 'align', return_value=h):
                st.run(w, a, d, 120)
        return list(st.read(d/'summary.tsv', st.SUMMARY))[1]

    def test_span_and_replay(self):
        result = self.execute()
        self.assertEqual(result['decision'], 'CONDITIONAL_SPAN')
        self.assertEqual(result['spanning_groups'], '2')
        self.assertEqual(result['called_bp'], '240')
        d, re = self.root/'out', self.root/'replay'
        self.assertIn(self.seq[120:360], (d/'blocks.fa').read_text())
        with patch.object(st, 'align', side_effect=AssertionError):
            st.run(None, None, re, replay=d)
        self.assertFalse((re/'blocks.fa').exists())
        for path in d.glob('*.tsv'):
            self.assertEqual(path.read_bytes(), (re/path.name).read_bytes())
            self.assertNotIn(self.seq[120:160], path.read_text())
        reverse = [r for r in st.read(d/'projections.tsv', st.PROJECTIONS) if r['sample'] == '3']
        self.assertEqual([(r['start'], r['end']) for r in reverse],
                         [('1240', '1360'), ('1120', '1240')])

    def test_copies_cannot_outvote_another_lineage(self):
        self.rows[3][2] = self.rows[2][2]
        result = self.execute()
        self.assertEqual(result['called_bp'], '0')
        self.assertEqual(result['spanning_groups'], '1')

    def test_discordance_blocks_only_the_affected_arm(self):
        self.anchors[7][3] = 'other'
        result = self.execute()
        self.assertEqual((result['left_bp'], result['right_bp']), ('120', '0'))
        self.assertEqual(result['decision'], 'SPLIT')

    def test_outer_conflict_splits_even_when_both_sides_agree(self):
        self.anchors[8][6] = '-'
        result = self.execute()
        self.assertEqual((result['blocks'], result['called_bp']), ('2', '240'))
        self.assertEqual(result['decision'], 'SPLIT')
        arms = list(st.read(self.root/'out'/'arms.tsv', st.ARMS))
        self.assertEqual(arms[2]['outer'], 'FLIPPED')

    def test_prior_failure_blocks_join(self):
        self.rows[3][8] = 'FAIL'
        self.assertEqual(self.execute()['decision'], 'SPLIT')

    def test_multiple_and_unverified_hits_do_not_support_externals(self):
        self.anchors.append(self.anchors[6])
        self.anchors[7][-1] = 'MAP'
        self.assertEqual(self.execute()['decision'], 'UNKNOWN')
        arms = list(st.read(self.root/'out'/'arms.tsv', st.ARMS))
        self.assertEqual((arms[2]['left'], arms[2]['right']), ('MULTIPLE', 'UNVERIFIED'))

    def test_split_alignment_cannot_join(self):
        q = self.seq
        hsps = [(0, 0, True, q[:240], q[:240]), (240, 240, True, q[240:], q[240:])]
        result = st.project(hsps, 240, 120, [(30, 180), (300, 450)], q)
        self.assertEqual(result[1:3], (0, 0))
        self.assertEqual(result[4][120], '0')

    def test_reverse_competing_copy(self):
        q = self.seq
        hsps = [(0, 0, True, q, q), (0, 959, False, q, q)]
        result = st.project(hsps, 240, 120, [(30, 180), (300, 450)], q+q)
        self.assertEqual(result[:3], (240, 0, 0))
        self.assertEqual(result[4], '0'*240)

    def test_conflicting_or_disjoint_alleles_break_link(self):
        # Both bases have a two-group majority. Only one group supports the
        # actual pair when divergent alleles or conflicting copies are removed.
        for case in [[('a', '00'), ('b', '10'), ('c', '01')],
                     [('a', '00'), ('b', '00'), ('b', '01'), ('c', '10')]]:
            rows = [dict(role='pivot' if group == 'p' else 'external', group=group,
                         alleles='0'*11+codes+'0'*11, links='0'+'1'*23,
                         raw_span='1', usable=True) for group, codes in [('p', '00')]+case]
            for strict, expected in [(True, 'SPLIT'), (False, 'CONDITIONAL_SPAN')]:
                summaries = []
                st.reconstruct('L', 'deep', rows, None, summaries, [], [], strict=strict)
                self.assertEqual(summaries[0][-1], expected)
                self.assertEqual(summaries[0][3], 24)

    def test_group_leak_rejected(self):
        self.rows[2][2] = self.rows[0][2]
        with self.assertRaises(ValueError):
            self.execute()

    @unittest.skipUnless(shutil.which('blastn'), 'optional BLASTN live integration')
    def test_live_inserted_donor_cannot_span(self):
        self.rows[2][-1] = self.seq[:240]+'T'*80+self.seq[240:]
        self.anchors[7][4:6] = [1380, 1530]
        result = self.execute(live=True)
        self.assertEqual(result['spanning_groups'], '1')
        self.assertEqual(result['decision'], 'SPLIT')


if __name__ == '__main__':
    unittest.main()

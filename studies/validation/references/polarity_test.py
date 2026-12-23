"""Direct alignment checks for both strand directions, gaps, and ambiguity."""
import unittest

from polarity_score import decide, select, trace


def example(n=100, reverse=False):
    sequence = ('ACGT'*((120+n+3)//4))[:120+n]
    a, b = 501, 620+n
    if reverse:
        a, b = b, a
    return ['q','c',800+n,341,460+n,a,b,300,1e-10,sequence,sequence]


class Tests(unittest.TestCase):
    def test_full_reverse(self):
        for reverse in (False,True):
            hit = trace(example(reverse=reverse))
            self.assertEqual((hit['start'],hit['end']),(560,660))

    def test_join(self):
        for reverse in (False,True):
            hit = trace(example(0,reverse))
            self.assertEqual((hit['start'],hit['end']),(560,560))

    def test_gap_at_join(self):
        row = example(0)
        row[-2] = row[-2][:60]+'-'*8+row[-2][60:]
        row[-1] = row[-1][:60]+'A'*8+row[-1][60:]
        row[6] += 8
        self.assertIsNone(trace(row))

    def test_missing_body(self):
        row = example()
        row[-1] = row[-1][:60]+'-'*100+row[-1][-60:]
        row[6] -= 100
        self.assertIsNone(trace(row))

    def test_competing_alternatives(self):
        a = dict(trace(example()),mode='full')
        b = dict(trace(example(0)),mode='join')
        self.assertEqual(select([a,b])[0],'BOTH_FORMS')
        self.assertEqual(select([a,dict(a,contig='other')])[0],'COMPETITOR')
        self.assertEqual(decide(select([a]),select([a]),False),'!')
        self.assertEqual(decide(select([a]),select([dict(a,strand='-')]),False),'F')
        self.assertEqual(decide(select([a]),select([b]),True),'!')
        self.assertEqual(decide(select([]),select([b]),True),'?')


if __name__ == '__main__':
    unittest.main()

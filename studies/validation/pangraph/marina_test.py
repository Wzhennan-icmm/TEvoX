from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from marina_corridor import passing,directed,components,longest
from marina_score import concordance
from marina_verify import occurrences


def row(start=1,end=101,source=1,cigar='101='):
    return dict(qstart=source,qend=source+100,sstart=start,send=end,cigar=cigar)


class Physical(unittest.TestCase):
    def test_center_support(self):
        self.assertEqual(list(passing('='*24)),[12])
        self.assertFalse(list(passing('='*12+'D'+'='*12)))
        self.assertFalse(list(passing('X'*7+'='*17)))
        self.assertEqual(list(passing('X'*6+'='*17+'X')),[12])

    def test_repeats_and_reverse(self):
        first = row()
        self.assertEqual(len(directed([first])),78)
        self.assertEqual(len(directed([first,first])),78)
        self.assertFalse(directed([first,row(start=155,end=255)]))
        self.assertFalse(directed([first,row(start=101,end=1)]))
        self.assertFalse(directed([row(start=101,end=1)]))
        self.assertRaises(ValueError,directed,[row(cigar='100=')])

    def test_true_insert(self):
        hit = row(end=149,cigar='50=48D51=')
        self.assertNotIn((50,50),directed([hit]))
        self.assertIn((62,110),directed([hit]))
        self.assertIn((38,38),directed([hit]))

    def test_graph_component(self):
        g = defaultdict(set)
        for a,b in [('x','y'),('a','b'),('b','c')]:
            g[a].add(b)
            g[b].add(a)
        self.assertEqual(sorted(map(len,components(g))),[2,3])
        self.assertEqual(longest([True,False,True,True,False]),2)
        self.assertEqual(longest([]),0)

    def test_assembly_occurrences(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/'sample.fa'
            p.write_text('>a\nAAAA\n>b\nTTT\n')
            self.assertEqual(list(occurrences(p,{'left':'AAA'})),
                             [('left','a',0,3,'+'),('left','a',1,4,'+'),('left','b',0,3,'-')])

    def test_conflict_blocks_union(self):
        self.assertEqual(concordance((True,2),(True,3)),(False,-1,True))
        self.assertEqual(concordance((True,2),(True,2)),(True,2,False))
        self.assertEqual(concordance((False,2),(True,3)),(True,3,False))
        self.assertEqual(concordance((False,3),(False,3)),(False,-1,False))


if __name__=='__main__':
    unittest.main()

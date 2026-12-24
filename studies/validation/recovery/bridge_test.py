from collections import defaultdict
import unittest
from bridge import AXIS, runs, reciprocals, diagnose, direct, indirect, annotate, classify


def block(q,t,a,b):
    return dict(query=q,subject=t,q_start=a,t_start=b,q_end=a+20,t_end=b+20,
                identity=100,span=20,operations='20=')


class TestBridge(unittest.TestCase):
    def test_gaps(self):
        r = block('q','s',1700,1800)
        r.update(operations='8=1X3I8=',span=20,q_end=1717,t_end=1820)
        self.assertEqual(list(runs(r)),[(1704,1804),(1705,1805),(1713,1816)])
        r['q_end']+=1
        with self.assertRaises(ValueError):
            list(runs(r))

    def test_unique_both_ways(self):
        rows = [block('q','t',1600,1700),block('t','q',1700,1600)]
        self.assertEqual(reciprocals(rows,20)['q','t'][1604],1704)
        self.assertFalse(reciprocals(rows[:1],20)['q','t'])
        self.assertFalse(reciprocals(rows+[block('q','t',1600,1800)],20)['q','t'])

    def test_interruption(self):
        mapping = {i:200+i for i in range(100)}
        self.assertEqual(diagnose(mapping,50)[-1],'CONTIGUOUS')
        self.assertEqual(diagnose({k:v+(k>=50)*96 for k,v in mapping.items()},50)[-1],'INTERRUPTED')
        self.assertEqual(diagnose({k:v for k,v in mapping.items() if abs(k-50)>6},50)[-1],'UNRESOLVED')
        self.assertEqual(diagnose({k:v for k,v in mapping.items() if k<50},50)[-1],'ONE_SIDED')

    def test_bridge_contradiction(self):
        m = defaultdict(dict)
        m[AXIS,'droSec1']={1:3}
        m['droSec1','suzukii']={3:9}
        m[AXIS,'suzukii']={1:9}
        self.assertEqual(direct(m,'suzukii'),{1:9})
        origin = defaultdict(dict,suzukii={1:9},biarmipes={1:8})
        m['suzukii','kikkawai']={9:7}
        self.assertEqual(indirect(m,origin,'kikkawai'),{1:7})
        m['biarmipes','kikkawai']={8:4}
        self.assertEqual(indirect(m,origin,'kikkawai'),{})
        m[AXIS,'suzukii'][1]=4
        self.assertEqual(direct(m,'suzukii'),{})

    def test_projection(self):
        r = dict(strand='-',contig='c',a=1000,b=7000,expected_left=4000)
        self.assertEqual(annotate(r,2300),4700)
        self.assertEqual(classify(r,'c',100000,102000,'+'),('DISTANT_FLIPPED',96000))
        self.assertEqual(classify(r,'d',4000,4010,'-'),('OTHER_CONTIG','.'))


if __name__=='__main__':
    unittest.main()

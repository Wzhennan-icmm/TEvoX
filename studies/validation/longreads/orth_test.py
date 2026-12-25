"""Orientation, clipping and conservative competition tests."""
import unittest
from orth_project import W, check, contiguous
from orth_audit import terminal


def example(reverse=False,n=0):
    a=20000 if not reverse else -20000
    z='-' if reverse else '+'
    def hit(start,length):
        return 'arm',z,{i:(start+i,True) for i in range(length)}
    hits={'sL':hit(a-W,W),'sR':hit(a+n,W)}
    hits['sN' if n else 'sJ']=hit(a-W,2*W+n)
    return hits


class Placement(unittest.TestCase):
    def test_positive(self):
        for n in (0,214):
            plus=check('s','target',example(n=n),214)
            minus=check('s','target',example(True,n),214)
            self.assertEqual(plus[4:6],[20000,20000+n])
            self.assertEqual(minus[4:6],[20000-n,20000])
            self.assertEqual(plus[6:],minus[6:])
            self.assertEqual(plus[6],'LONG' if n else 'SHORT')
            self.assertEqual(plus[-2:],[2,2])

    def test_word(self):
        for i in [W-1,W]:
            h=example()
            d=h['sJ'][2]
            d[i]=(d[i][0],False)
            self.assertEqual(check('s','target',h,214)[6:8],['SHORT',0])

    def test_continuity(self):
        h=example()
        d=h['sJ'][2]
        del d[W+11]
        self.assertIsNone(contiguous(d,W))
        self.assertEqual(check('s','target',h,214)[6],'NO_SPAN')

    def test_strict_tips(self):
        h=example()
        del h['sR'][2][0]
        self.assertEqual(check('s','target',h,214)[-1],2)
        self.assertEqual(terminal(h,'s','R',20000),11)
        self.assertEqual(terminal(h,'s','L',20000),12)

    def test_competition(self):
        h=example()
        h['sN']=example(n=214)['sN']
        self.assertEqual(check('s','target',h,214)[6],'CONFLICT')

    def test_opposite(self):
        h=example()
        h['sR']=example(True)['sR']
        self.assertEqual(check('s','target',h,214)[-2:],[1,1])


if __name__=='__main__':
    unittest.main()

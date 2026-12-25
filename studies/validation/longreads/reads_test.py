"""Archive projection and missing-molecule sensitivity regressions."""
import random
import unittest

from zmw import components
from native_fetch import Remote
from sra_columns import directory


class GroupingTest(unittest.TestCase):
    def test_linkage(self):
        rng=random.Random(32022)
        for _ in range(80):
            n=rng.randrange(2,45)
            rows=[dict(query=str(i*100+rng.randrange(100)),start=rng.randrange(5000),
                       end=5000+rng.randrange(5000)) for i in range(n)]
            clusters=components(rows,4,200)
            got={frozenset(r['query'] for r in g) for g in clusters}
            expect=set()
            for x in rows:
                block=[x]
                for y in block:
                    for z in rows:
                        if z in block:continue
                        if any(abs(int(y[k])-int(z[k]))<=d for k,d in
                               [('query',4),('start',200),('end',200)]):
                            block.append(z)
                expect.add(frozenset(r['query'] for r in block))
            self.assertEqual(got,expect)

    def test_invalid_archive(self):
        with self.assertRaises(ValueError):
            directory(b'invalid'*4)
        with self.assertRaises(ValueError):
            Remote(dict(locations=[dict(link='https://example.invalid/sra/SRR1/SRR1')]))


if __name__=='__main__':
    unittest.main()

"""Bidirectional chain projection and comparison against a per-base oracle."""

from collections import defaultdict
import gzip
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tevox_chains import Block, ChainMap


def load(data, compressed=False):
    with TemporaryDirectory() as directory:
        path = Path(directory) / "test.chain"
        raw = data.encode()
        path.write_bytes(gzip.compress(raw) if compressed else raw)
        return ChainMap(path)


class ChainTests(unittest.TestCase):
    def test_gaps_clipping_and_touching_chains(self):
        data = """# header
chain 50 chr1 100 + 30 32 chrX 100 + 26 28 9
2

chain 100 chr1 100 + 0 30 chrX 100 + 1 26 7
10 10 5
10
"""
        for compressed in (False, True):
            m = load(data, compressed)
            self.assertEqual(m.ref_sizes, {"chr1": 100})
            self.assertEqual(m.sample_sizes, {"chrX": 100})
            self.assertEqual(m.from_ref("chr1", 7, 31), [
                Block(7, 10, "chrX", 8, 11, "+", 7),
                Block(20, 30, "chrX", 16, 26, "+", 7),
                Block(30, 31, "chrX", 26, 27, "+", 9)])
            self.assertEqual(m.to_ref("chrX", -10, 17), [
                Block(1, 11, "chr1", 0, 10, "+", 7),
                Block(16, 17, "chr1", 20, 21, "+", 7)])
            self.assertEqual(m.from_ref("chr1", 10, 20), [])
            self.assertEqual(m.to_ref("chrX", 11, 16), [])
            self.assertEqual(m.from_ref("chr1", 5, 5), [])
            self.assertEqual(m.to_ref("missing", 1, 3), [])
            with self.assertRaises(ValueError):
                m.to_ref("chrX", 2, 1)

    def test_reverse_indels_and_partial_blocks(self):
        m = load("chain 10 A 130 + 100 125 q 100 - 20 46 5\n10 5 6\n10\n")
        self.assertEqual(m.from_ref("A", 103, 124), [
            Block(103, 110, "q", 70, 77, "-", 5),
            Block(115, 124, "q", 55, 64, "-", 5)])
        self.assertEqual(m.to_ref("q", 55, 77), [
            Block(55, 64, "A", 115, 124, "-", 5),
            Block(70, 77, "A", 103, 110, "-", 5)])

    def test_reverse_with_ambiguity_on_both_axes(self):
        m = load("""chain 100 A 50 + 0 50 x 100 - 0 50 1
50
chain 10 C 10 + 0 4 x 100 + 68 72 2
4
chain 10 D 10 + 0 3 x 100 + 82 85 3
3
chain 10 A 50 + 35 38 y 20 + 0 3 4
3
""")
        self.assertEqual(m.from_ref("A", 0, 50), [
            Block(0, 15, "x", 85, 100, "-", 1),
            Block(18, 28, "x", 72, 82, "-", 1),
            Block(32, 35, "x", 65, 68, "-", 1),
            Block(38, 50, "x", 50, 62, "-", 1)])
        self.assertEqual(m.to_ref("x", 0, 100), [
            Block(50, 62, "A", 38, 50, "-", 1),
            Block(65, 68, "A", 32, 35, "-", 1),
            Block(72, 82, "A", 18, 28, "-", 1),
            Block(85, 100, "A", 0, 15, "-", 1)])
        self.assertEqual(m.from_ref("C", 0, 4), [])
        self.assertEqual(m.to_ref("y", 0, 3), [])

    def test_overlaps_are_counted_before_filtering(self):
        m = load("""chain 1 A 10 + 0 10 x 10 + 0 10 1
10
chain 1 A 10 + 0 10 y 10 + 0 10 2
10
chain 1 B 10 + 0 10 y 10 + 0 10 3
10
""")
        for c in ("A", "B"):
            self.assertEqual(m.from_ref(c, 0, 10), [])
        for c in ("x", "y"):
            self.assertEqual(m.to_ref(c, 0, 10), [])

    def test_large_sparse_coordinates(self):
        end = 2**35
        m = load(f"chain 1 A {end} + {end-10} {end} x {end} - 0 10 {end}\n10\n")
        self.assertEqual(m.to_ref("x", end-2, end+4), [
            Block(end-2, end, "A", end-10, end-8, "-", end)])

    def test_bad_chains(self):
        header = "chain 100 A 10 + 0 10 x 20 + 0 10 1\n"
        for data in ("", "10\n", header, header * 2, header + "0\n",
                     header + "9\n", header + "11\n", header + "5 -1 0\n5\n",
                     header.replace("10 +", "10 ?") + "10\n",
                     header.replace("A 10", "A 8") + "10\n",
                     header + "10\n" + header.replace("x 20", "x 30") + "10\n"):
            with self.subTest(data=data), self.assertRaises(ValueError):
                load(data)

    def test_randomized_base_oracle(self):
        rng = random.Random(17)
        ref, sample = defaultdict(list), defaultdict(list)
        chains = []
        for i in range(75):
            t, q = rng.choice("ABC"), rng.choice("xyz")
            length = rng.randint(1, 18)
            a, b = (rng.randint(0, 200-length) for _ in range(2))
            sign = rng.choice("+-")
            qb = b if sign == "+" else 200 - b - length
            chains.append(f"chain 1 {t} 200 + {a} {a+length} "
                          f"{q} 200 {sign} {qb} {qb+length} {i}\n{length}\n")
            for j in range(length):
                x, y = a+j, b+j if sign == "+" else b+length-1-j
                ref[t, x].append((q, y, sign, i))
                sample[q, y].append((t, x, sign, i))
        m = load("".join(chains))
        for project, names, src, dst in ((m.from_ref, "ABC", ref, sample),
                                         (m.to_ref, "xyz", sample, ref)):
            for c in names:
                for k in range(50):
                    a, b = sorted(rng.sample(range(201), 2)) if k else (0, 200)
                    expected = []
                    for p in range(a, b):
                        hits = src[c, p]
                        if len(hits) == 1 and len(dst[hits[0][:2]]) == 1:
                            expected.append((p, *hits[0]))
                    observed = []
                    for r in project(c, a, b):
                        self.assertGreater(r.end, r.start)
                        self.assertEqual(r.end-r.start, r.hi-r.lo)
                        for j, p in enumerate(range(r.start, r.end)):
                            y = r.lo+j if r.strand == "+" else r.hi-1-j
                            observed.append((p, r.contig, y, r.strand, r.chain))
                    self.assertEqual(observed, expected)


if __name__ == "__main__":
    unittest.main()

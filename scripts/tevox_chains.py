"""Bidirectionally unique projections through a UCSC chain file.

A chain's target (t) is the common reference. Its query (q) is the sample.
Every interval exposed here uses 0-based, half-open, forward coordinates.
Only gap-free blocks are indexed. Overlap on either axis masks that part of
the alignment, regardless of score, orientation, order or chain identifier.
"""

from array import array
from bisect import bisect_right
from collections import defaultdict
import gzip
from operator import itemgetter
from pathlib import Path
import sys
from typing import NamedTuple


class Block(NamedTuple):
    """Aligned [start, end) in the input and [lo, hi) on the output contig."""
    start: int
    end: int
    contig: str
    lo: int
    hi: int
    strand: str
    chain: int


class _Index:
    """Compact sorted intervals and a mask of positions covered at least twice."""
    __slots__ = ("starts", "sizes", "other", "ids", "prefix", "mask")

    def __init__(self, rows, axis):
        # Each raw tuple is (reference start, sample start, size, header index).
        rows.sort(key=itemgetter(axis))
        self.starts = array("Q", map(itemgetter(axis), rows))
        self.sizes = array("Q", map(itemgetter(2), rows))
        self.other = array("Q", map(itemgetter(1 - axis), rows))
        self.ids = array("I", map(itemgetter(3), rows))
        self.prefix = array("Q")
        self.mask = array("Q")
        far = 0
        for row in rows:
            start = row[axis]
            end = start + row[2]
            if start < far:
                # A previous block reaches 'far'. Thus [start,min(end,far))
                # is multiply aligned, including nested and crossing overlaps.
                stop = min(end, far)
                if self.mask and start <= self.mask[-1]:
                    if stop > self.mask[-1]:
                        self.mask[-1] = stop
                else:
                    self.mask.append(start)
                    self.mask.append(stop)
            if end > far:
                far = end
            self.prefix.append(far)


def _unique(mask, start, end):
    """Subtract the union of alternating mask start/end coordinates."""
    i = bisect_right(mask, start)
    if i % 2:
        start = mask[i]
        i += 1
    while start < end:
        if i == len(mask) or mask[i] >= end:
            yield start, end
            return
        yield start, mask[i]
        start = mask[i + 1]
        i += 2


class ChainMap:
    """Load one common-reference-to-sample chain, plain or gzip, into memory.

    Result blocks never span chain indels or ambiguous positions. Unknown
    contigs return no hits. A query that extends off a contig is clipped.
    """
    def __init__(self, path, *, distinct_records=False):
        # Some public chain sets reuse numeric IDs for separate records.
        # Orthology needs record identity to prevent bridging unrelated chains.
        self._record_ids = distinct_records
        self.ref_sizes = {}
        self.sample_sizes = {}
        self._headers = []
        path = Path(path)
        with path.open("rb") as raw:
            compressed = raw.read(2) == b"\x1f\x8b"
        with (gzip.open if compressed else open)(path, "rb") as stream:
            self._ref, self._sample = self._read(stream, path)

    def _read(self, stream, path):
        references, samples = defaultdict(list), defaultdict(list)
        active = False
        for line_no, line in enumerate(stream, 1):
            fields = line.split()
            if not fields or fields[0].startswith(b"#"):
                continue
            if fields[0] == b"chain":
                if active or len(fields) != 13:
                    raise ValueError(f"{path}:{line_no}: invalid or premature chain header")
                tname = sys.intern(fields[2].decode())
                qname = sys.intern(fields[7].decode())
                tn, t, tend = int(fields[3]), int(fields[5]), int(fields[6])
                qn, q, qend = int(fields[8]), int(fields[10]), int(fields[11])
                identifier = int(fields[12])
                if (not 0 <= t < tend <= tn or not 0 <= q < qend <= qn
                        or fields[4] not in (b"+", b"-") or fields[9] not in (b"+", b"-")
                        or identifier < 0 or int(fields[1]) < 0
                        or self.ref_sizes.setdefault(tname, tn) != tn
                        or self.sample_sizes.setdefault(qname, qn) != qn):
                    raise ValueError(f"{path}:{line_no}: invalid bounds, orientation or contig size")
                trev, qrev = fields[4] == b"-", fields[9] == b"-"
                index = len(self._headers)
                self._headers.append((tname, qname, "-" if trev != qrev else "+",
                                      index if self._record_ids else identifier))
                ref, sample = references[tname], samples[qname]
                active = True
                continue
            if not active or len(fields) not in (1, 3):
                raise ValueError(f"{path}:{line_no}: unexpected chain block")
            n = int(fields[0])
            if n <= 0 or t + n > tend or q + n > qend:
                raise ValueError(f"{path}:{line_no}: block outside chain")
            row = (tn - t - n if trev else t, qn - q - n if qrev else q, n, index)
            ref.append(row)
            sample.append(row)
            t += n
            q += n
            if len(fields) == 1:
                if t != tend or q != qend:
                    raise ValueError(f"{path}:{line_no}: block lengths disagree with header")
                active = False
            else:
                dt, dq = int(fields[1]), int(fields[2])
                if dt < 0 or dq < 0:
                    raise ValueError(f"{path}:{line_no}: negative gap")
                t += dt
                q += dq
        if active or not self._headers:
            raise ValueError(f"{path}: truncated or empty chain file")
        # Lists share block tuples during construction. Drop them progressively
        # instead of retaining two additional Python objects per aligned run.
        for name in references:
            references[name] = _Index(references[name], 0)
        for name in samples:
            samples[name] = _Index(samples[name], 1)
        return dict(references), dict(samples)

    def _project(self, contig, start, end, source, dest, out_axis):
        if end < start:
            raise ValueError("reversed interval: always use forward coordinates")
        index = source.get(contig)
        if index is None or end == start:
            return []
        result = []
        # A prefix maximum is necessary when a short nested alignment ends
        # before the interval but its longer enclosing alignment still spans it.
        for a, b in _unique(index.mask, start, end):
            i = bisect_right(index.prefix, a)
            while i < len(index.starts) and index.starts[i] < b:
                base = index.starts[i]
                n = index.sizes[i]
                other = index.other[i]
                header = self._headers[index.ids[i]]
                i += 1
                x, y = max(a, base), min(b, base + n)
                if x >= y:
                    continue
                name, strand, chain = header[out_axis], header[2], header[3]
                if strand == "+":
                    shift = other - base
                    for u, v in _unique(dest[name].mask, x + shift, y + shift):
                        result.append(Block(u - shift, v - shift, name, u, v, strand, chain))
                else:
                    flip = other + n + base
                    first = len(result)
                    for u, v in _unique(dest[name].mask, flip - y, flip - x):
                        result.append(Block(flip - v, flip - u, name, u, v, strand, chain))
                    if len(result) - first > 1:
                        result[first:] = reversed(result[first:])
                # This block covers the rest of the unique run. In particular
                # don't rescan short nested blocks for every gap between them.
                if y == b:
                    break
        return result

    def from_ref(self, contig, start, end):
        """Map a reference interval to the sample, ordered on the reference."""
        return self._project(contig, start, end, self._ref, self._sample, 1)

    def to_ref(self, contig, start, end):
        """Map a sample interval to the reference, ordered on the sample."""
        return self._project(contig, start, end, self._sample, self._ref, 0)

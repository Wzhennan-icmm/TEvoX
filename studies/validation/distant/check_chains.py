#!/usr/bin/env python3
"""Independent two-flank location check through six UCSC dm3 liftOver chains."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path
from statistics import median

BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/"
DIGESTS = {
    "dm6": "c555bfade052c339febae3d3b78e0f0fedcfcd4c4a74c86adcc0e27358662459",
    "droAna2": "46c4870d57359d1ce0bc83ae89e1b6e8984c9d4ffd2bb2bee690b9bab08c9623",
    "droEre1": "058b9268ad33295d8acd300b29686fc91b486ee7d97d1d6e0f023b9b549c0f45",
    "droSec1": "c8137b5ba0076d2cfaf5f657f557b49287ec066a47816a1083f6125a64f71f10",
    "droSim1": "d9a4e832891383ddf15e38b5b906977078f68c573c67a06d24b848cf3580dcd6",
    "droYak2": "62b37d7d47671473d7aa249f463e7b0d6cb8d113fec39b7f2dd179720076e028",
}
REQUIRED = "source source_contig source_start source_end target target_contig target_start target_end strand".split()
EXTRA = ("chain_left_bp chain_right_bp chain_contig chain_strand chain_left_pos chain_right_pos "
         "chain_max_error chain_100 chain_500 chain_reason").split()
FLANK, MIN_BP = 100, 20
AMBIGUOUS = object()


def filename(sample):
    return "dm3To" + sample[0].upper() + sample[1:] + ".over.chain.gz"


def verify(folder):
    paths = {}
    for sample, digest in DIGESTS.items():
        path = folder / filename(sample)
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"missing or changed {path}, expected {BASE}{path.name} SHA256 {digest}")
        paths[sample] = path
    return paths


def project(path, wanted, inverse):
    """Only retain hits at requested bases. A second placement masks that base."""
    hits = {}
    positions = {name: sorted(points) for name, points in wanted.items() if points}
    if not positions:
        return hits
    with gzip.open(path, "rb") as f:
        active = False
        for line in f:
            if line.startswith(b"chain "):
                cols = line.split()
                if cols[4] != b"+" or cols[9] not in (b"+", b"-"):
                    raise ValueError(f"invalid chain orientation in {path}")
                dm, sample = cols[2].decode(), cols[7].decode()
                src, dst = (sample, dm) if inverse else (dm, sample)
                points = positions.get(src)
                active = False
                if not points:
                    continue
                x, y = int(cols[5]), int(cols[10])
                length, rev = int(cols[8]), cols[9] == b"-"
                lo, hi = (y, int(cols[11])) if inverse else (x, int(cols[6]))
                if inverse and rev:
                    lo, hi = length - hi, length - lo
                left, right = bisect_left(points, lo), bisect_left(points, hi)
                if left == right:
                    continue
                pending = points[left:right]
                if inverse and rev:
                    pending = [length - 1 - p for p in reversed(pending)]
                index, active = 0, True
            elif active and not line.startswith(b"#") and line.strip():
                fields = line.split()
                size = int(fields[0])
                a, b = (y, x) if inverse else (x, y)
                while index < len(pending) and pending[index] < a + size:
                    p = pending[index]
                    index += 1
                    if p < a:  # A base in the preceding gap is unmapped.
                        continue
                    q = b + p - a
                    key = (src, length - 1 - p if inverse and rev else p)
                    value = (dst, length - 1 - q if not inverse and rev else q, rev)
                    hits[key] = AMBIGUOUS if key in hits else value
                if len(fields) == 3:
                    x += size + int(fields[1])
                    y += size + int(fields[2])
                else:
                    active = False
                if index == len(pending):
                    active = False
    return hits


def windows(row):
    a, b = int(row["source_start"]), int(row["source_end"])
    return ((a, range(max(0, a - FLANK), a)), (b, range(b, b + FLANK)))


def maps(paths, rows):
    def requests():
        return defaultdict(lambda: defaultdict(set))

    needed = requests()
    for row in rows:
        for _, bases in windows(row):
            needed[row["source"]][row["source_contig"]].update(bases)
    to_dm = {s: project(paths[s], points, True) for s, points in needed.items()}
    needed = requests()
    for row in rows:
        lookup = to_dm[row["source"]]
        for _, bases in windows(row):
            for p in bases:
                hit = lookup.get((row["source_contig"], p))
                if isinstance(hit, tuple):
                    needed[row["target"]][hit[0]].add(hit[1])
    from_dm = {s: project(paths[s], points, False) for s, points in needed.items()}

    # A forward mapping alone can project distinct dm3 bases to a single
    # target copy. Require a unique inverse on the destination as well.
    needed = requests()
    for s, mapping in from_dm.items():
        for hit in mapping.values():
            if isinstance(hit, tuple):
                needed[s][hit[0]].add(hit[1])
    reverse = {s: project(paths[s], points, True) for s, points in needed.items()}
    for s, mapping in from_dm.items():
        for key, hit in mapping.items():
            if isinstance(hit, tuple) and reverse[s][hit[:2]] != (*key, hit[2]):
                mapping[key] = AMBIGUOUS
    return to_dm, from_dm


def assess(row, to_dm, from_dm):
    a, b = int(row["target_start"]), int(row["target_end"])
    source = to_dm[row["source"]]
    target = from_dm.get(row["target"], {})
    result = dict.fromkeys(EXTRA, ".")

    def report(status, reason):
        result.update(chain_100=status, chain_500=status, chain_reason=reason)
        return result

    ambiguous = False
    sides = []
    for name, (boundary, bases) in zip(("left", "right"), windows(row)):
        anchors = []
        for p in bases:
            h = source.get((row["source_contig"], p))
            if h is AMBIGUOUS:
                ambiguous = True
                continue
            if not h:
                continue
            k = target.get(h[:2])
            if k is AMBIGUOUS:
                ambiguous = True
                continue
            if not k:
                continue
            rev = h[2] != k[2]
            # Reverse orientation transforms a base coordinate with size-1-p
            # but a half-open interbase coordinate with size-p.
            pred = k[1] + (1 + p - boundary if rev else boundary - p)
            anchors.append(((h[0], h[2], k[0], rev), h[1], k[1], pred))
        result[f"chain_{name}_bp"] = len(anchors)
        sides.append(anchors)
        if len({item[0] for item in anchors}) > 1:
            ambiguous = True
    if ambiguous:
        return report("AMBIGUOUS", "MULTIPLE_MAPPINGS")
    if min(map(len, sides)) < MIN_BP:
        return report("UNAVAILABLE", "INSUFFICIENT_FLANK")
    left, right = sides
    if left[0][0] != right[0][0]:
        return report("CONFLICT", "INCONSISTENT_FLANKS")
    _, dm_rev, contig, rev = left[0][0]
    strand = "-" if rev else "+"
    result.update(chain_contig=contig, chain_strand=strand)
    for col, negative in ((1, dm_rev), (2, rev)):
        first, second = (right, left) if negative else (left, right)
        if max(item[col] for item in first) >= min(item[col] for item in second):
            return report("CONFLICT", "ORDER")
    x, y = [median(item[3] for item in side) for side in sides]
    result.update(chain_left_pos=x, chain_right_pos=y)
    if contig != row["target_contig"]:
        return report("CONFLICT", "CONTIG")
    if strand != row["strand"]:
        return report("CONFLICT", "STRAND")
    lx, rx = (b, a) if rev else (a, b)
    error = max(abs(x - lx), abs(y - rx))
    result.update(chain_max_error=error, chain_100="MATCH" if error <= 100 else "CONFLICT",
                  chain_500="MATCH" if error <= 500 else "CONFLICT",
                  chain_reason="CONCORDANT" if error <= 100 else "POSITION")
    return result


def check(paths, calls, output):
    with calls.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames or []
        if (len(set(header)) != len(header) or not set(REQUIRED) <= set(header)
                or set(EXTRA).intersection(header)):
            raise ValueError("missing, duplicate or conflicting candidate columns")
        rows = list(reader)
    for i, row in enumerate(rows, 2):
        if (None in row or None in row.values() or row["strand"] not in ("+", "-")
                or row["source"] == row["target"]):
            raise ValueError(f"invalid record at line {i}")
        for axis in ("source", "target"):
            if (row[axis] not in paths or not row[axis + "_contig"]
                    or not 0 <= int(row[axis + "_start"]) <= int(row[axis + "_end"])):
                raise ValueError(f"invalid {axis} at line {i}")
    mapping = maps(paths, rows)
    counts = {k: Counter() for k in ("chain_100", "chain_500")}
    with output.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header + EXTRA, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in rows:
            row.update(assess(row, *mapping))
            for key in counts:
                counts[key][row[key]] += 1
            w.writerow(row)
    for key, count in counts.items():
        print(key, "rows", len(rows), dict(count))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chains", type=Path, required=True)
    ap.add_argument("--calls", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    check(verify(args.chains), args.calls, args.output)

#!/usr/bin/env python3
"""Recheck maximum compatibility support with a second bootstrap stream."""
from argparse import ArgumentParser
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_compatibility import infer


def resample(matrix, seed=41, replicates=2000):
    with matrix.open() as stream:
        rows = csv.reader(stream, delimiter='\t')
        names = next(rows)[1:]
        counts = Counter(''.join(r[1:]) for r in rows)
    branches, diag = infer(names, counts)
    labels = sorted(counts)
    n = sum(counts.values())
    weights = np.array([counts[p] for p in labels])/n
    rng = np.random.default_rng(seed)
    hits = Counter()
    for _ in range(replicates):
        sample = {k: int(v) for k, v in zip(labels, rng.multinomial(n, weights)) if v}
        edges, _ = infer(names, sample)
        hits.update(side for side, b in edges.items() if b['eligible'])
    return dict(seed=seed, replicates=replicates, numpy=np.__version__, original=diag,
                matrix_sha256=hashlib.sha256(matrix.read_bytes()).hexdigest(), loci=n,
                splits={','.join(sorted(s)): dict(**b, bootstrap_pct=100*hits[s]/replicates)
                        for s, b in branches.items()})


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--matrix', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = resample(args.matrix)
    with args.output.open('x') as out:
        json.dump(result, out, sort_keys=True, indent=2)
        out.write('\n')

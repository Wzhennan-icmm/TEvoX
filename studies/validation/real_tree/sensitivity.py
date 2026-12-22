#!/usr/bin/env python3
"""Independent resampling sensitivity of the originally reported split decisions.

Use a fresh random stream on the filtered matrix, with multiplicities in
first-locus order. This changes neither estimator nor any published tree.
"""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
import tevox_tree as tree
from run_panel import sha, save


def read(folder, groups=False):
    source = folder / 'jaccard.matrix.tsv'
    hashed = sha(source)
    keys = set()
    for method in (['groups'] if groups else ['jaccard', 'quartet']):
        report = json.loads((folder / (method + '.tree.json')).read_text())
        if report['output_sha256']['.matrix.tsv'] != hashed:
            raise ValueError('mismatched matrices')
        with (folder / (method + '.splits.tsv')).open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if 60 <= float(row['bootstrap_pct']) <= 80:
                    keys.add((method, row['side_a']))
    with source.open() as f:
        rows = csv.reader(f, delimiter='\t')
        names = next(rows)[1:]
        counts = Counter()
        blocks = defaultdict(Counter)
        for locus, *calls in rows:
            pattern = ''.join(calls)
            counts[pattern] += 1
            blocks[locus.split('_', 1)[0]][pattern] += 1
    return hashed, names, counts, blocks, keys


def estimate(names, sample, pairs, groups=False):
    if groups:
        edges, _ = tree.quartets.infer(names, sample, min_votes=3, coverage="groups")
        for s, edge in edges.items():
            if edge['eligible']:
                yield 'groups', ','.join(sorted(s))
        return
    scores = tree.similarities(sample, pairs, 1)
    if len(scores) == len(pairs):
        for s in tree.supported_sides(tree.evidence(names, sample, scores), len(names)):
            yield 'jaccard', ','.join(sorted(s))
    edges, _ = tree.quartets.infer(names, sample, min_votes=3)
    for s, edge in edges.items():
        if edge['eligible']:
            yield 'quartet', ','.join(sorted(s))


def support(names, counts, blocks, n, seed, groups=False):
    rng = np.random.default_rng(seed)
    pairs = {(names[i], names[j]): (i, j) for i, j in combinations(range(len(names)), 2)}
    hits = Counter()
    if blocks:
        values = list(blocks.values())
        for _ in range(n):
            sample = Counter()
            for k in rng.integers(len(values), size=len(values)):
                sample.update(values[k])
            hits.update(estimate(names, sample, pairs, groups))
    else:
        total = sum(counts.values())
        weights = np.array(list(counts.values())) / total
        for _ in range(n):
            mult = rng.multinomial(total, weights)
            sample = {p: int(m) for p, m in zip(counts, mult) if m}
            hits.update(estimate(names, sample, pairs, groups))
    return {m: {s: round(100 * hits[method, s] / n, 3)
                for method, s in sorted(hits) if method == m}
            for m in (('groups',) if groups else ('jaccard', 'quartet'))}


def run(folder, n, seed, groups=False):
    hashed, names, counts, blocks, keys = read(folder, groups)
    out = dict(matrix_sha256=hashed, near_threshold=sorted(keys),
               seed=seed, replicates=n, numpy=np.__version__)
    pooled = len(blocks) == 10 and all(b.startswith('chr') for b in blocks)
    if keys or pooled or 'dm6' in names:
        out['locus'] = support(names, counts, None, n, seed, groups)
    if pooled:
        out['window'] = support(names, counts, blocks, n, seed, groups)
    save(folder / ('groups.sensitivity.json' if groups else 'sensitivity.json'), out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folders', type=Path, nargs='+')
    ap.add_argument('--replicates', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=41)
    args = ap.parse_args()
    for folder in args.folders:
        run(folder, args.replicates, args.seed)

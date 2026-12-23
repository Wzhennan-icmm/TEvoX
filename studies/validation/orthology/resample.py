#!/usr/bin/env python3
"""Check polarized six-tip fits by direct enumeration and a second bootstrap stream."""
import argparse
from collections import Counter
import csv
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from pathlib import Path
import numpy as np


@lru_cache(None)
def resolutions(tips):
    if len(tips) == 1:
        return (frozenset(),)
    trees = []
    for size in range(1, len(tips)):
        for group in combinations(tips[1:], size-1):
            a = (tips[0], *group)
            b = tuple(t for t in tips if t not in a)
            for first in resolutions(a):
                for second in resolutions(b):
                    trees.append(first | second | {frozenset(tips)})
    return tuple(trees)


def label(group):
    return ','.join(sorted(group))


def examine(names, sites, total, seed=41, n=2000):
    """Exhaustive rooted clade matching independent of the bit-vector solver."""
    universe = frozenset(names)
    trees = [r - {universe} for r in resolutions(tuple(names))]
    counts = Counter(sites.values())
    patterns = sorted(counts)
    families = {}
    for p in patterns:
        pos = {g for g, c in zip(names, p) if c == '1'}
        neg = {g for g, c in zip(names, p) if c == '0'}
        families[p] = [set(s for s in tree if pos <= s and not neg & s) for tree in trees]
    # Include an extra category for all constant and uninformative characters.
    weights = np.array([counts[p] for p in patterns] + [total-len(sites)])
    rng = np.random.default_rng(seed)
    draws = np.vstack([weights, rng.multinomial(total, weights / total, size=n)])[:, :-1]
    table = np.array([[bool(x) for x in families[p]] for p in patterns], dtype=float)
    if not patterns:
        raise ValueError('no informative loci')
    fit = draws @ table
    winners = fit == fit.max(axis=1, keepdims=True)
    best = np.flatnonzero(winners[0])
    root = [sorted(label(c) for c in t if not any(c < s for s in t))
            for t in (trees[k] for k in best)]
    result = dict(seed=seed, replicates=n, numpy=np.__version__, loci=total,
                  informative=len(sites), compatible=int(fit[0].max()), optima=len(best),
                  root_children_non_singletons=root, splits={})
    assignments = {}
    for size in (2, 3):
        for a in combinations(names, size):
            side = frozenset(a)
            if size == 3 and min(names) not in a:
                continue
            either = {side, universe-side}
            if not all(trees[k] & either for k in best):
                continue
            # For every winning tree, the data must provide at least three
            # characters with a single possible placement supporting this edge.
            positions = np.array([[len(hits) == 1 and bool(hits & either)
                                   for hits in families[p]] for p in patterns], dtype=float)
            support = draws @ positions
            minimum = np.where(winners, support, np.inf).min(axis=1)
            result['splits'][label(side)] = dict(min_unique=int(minimum[0]),
                support_pct=100*int((minimum[1:] >= 3).sum())/n)
            if len(best) == 1:
                for i, p in enumerate(patterns):
                    if positions[i, best[0]]:
                        assignments[p] = label(side)
    return result, assignments


def run(args):
    with args.matrix.open() as f:
        records = csv.reader(f, delimiter='\t')
        header = next(records)
        names = header[1:]
        if len(set(names)) != 6 or len(names) != 6 or header[0] != 'locus_id':
            raise ValueError('expected a six-tip filtered matrix')
        sites = {}
        total = 0
        for locus, *calls in records:
            total += 1
            if len(calls) != 6 or not set(calls) <= set('10?'):
                raise ValueError('invalid character pattern')
            if calls.count('1') >= 2 and '0' in calls:
                sites[locus] = ''.join(calls)
    result, owners = examine(names, sites, total)
    result['matrix_sha256'] = hashlib.sha256(args.matrix.read_bytes()).hexdigest()
    if args.changes:
        result['masking'] = {}
        with args.changes.open() as f:
            changes = [(row['locus_id'], row['genome_id'])
                       for row in csv.DictReader(f, delimiter='\t') if row['locus_id'] in sites]
        for group in ['outgroup', 'ingroup', 'all']:
            reduced = dict(sites)
            for locus, genome in changes:
                if group == 'all' or (genome == args.outgroup) == (group == 'outgroup'):
                    p = reduced[locus]
                    i = names.index(genome)
                    reduced[locus] = p[:i]+'?'+p[i+1:]
            filtered = {k: p for k, p in reduced.items() if p.count('1') >= 2 and '0' in p}
            result['masking'][group] = examine(names, filtered, total)[0]
    with args.output.open('x') as f:
        json.dump(result, f, sort_keys=True, indent=2)
        f.write('\n')
    with args.output.with_suffix('.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['locus_id', *names, 'unique_split_in_single_optimum'])
        for locus, p in sites.items():
            writer.writerow([locus, *p, owners.get(p, '.')])


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--matrix', type=Path, required=True)
    ap.add_argument('--changes', type=Path)
    ap.add_argument('--outgroup', default='droAna2', help='only used for post hoc masking')
    ap.add_argument('--output', type=Path, required=True, help='fresh .json and sibling .tsv')
    run(ap.parse_args())

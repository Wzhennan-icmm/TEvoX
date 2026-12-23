#!/usr/bin/env python3
"""Blind unpolarized indel fit, linkage and ascertainment controls."""
import argparse
import csv
import json
import random
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from crossings import OUT, EXTRA, read
from indels import TAXA
from tevox_compatibility import _possible, _trees, infer
from tevox_nj import newick
from tevox_tree import tree_svg, write_table

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'orthology'))
import linkage
from linkage import REPLICATES, SEED
from itertools import combinations


@lru_cache(maxsize=1024)
def unique_patterns(taxa, patterns, optima):
    """Only use placements common to all optima. Complementary alleles agree."""
    common, union = optima[0], 0
    for tree in optima:
        common &= tree
        union |= tree
    by_side = {}
    while common:
        bit = common & -common
        common ^= bit
        code = bit.bit_length()-1
        side = frozenset(t for i, t in enumerate(taxa) if code & (1 << i))
        side = min((side, frozenset(taxa)-side), key=lambda x: (len(x), sorted(x)))
        by_side[','.join(sorted(side))] = [p for p in patterns if _possible(p) & union == bit]
    return by_side


def fit(taxa, counts):
    weights = [(_possible(p), v) for p, v in counts.items()]
    scores = {t: sum(v for m, v in weights if t & m) for t in _trees(len(taxa))}
    best = max(scores.values())
    optima = tuple(t for t in scores if scores[t] == best)
    shared = unique_patterns(taxa, tuple(sorted(counts)), optima)
    return shared, best, len(optima)


def bootstrap(taxa, matrix, blocks):
    rng = random.Random(SEED)
    units = [[matrix[k] for k in b] for b in blocks]
    hits = Counter()
    for _ in range(REPLICATES):
        counts = Counter(p for block in rng.choices(units, k=len(units)) for p in block)
        shared = fit(taxa, counts)[0]
        for key, pats in shared.items():
            if sum(counts[p] for p in pats) >= 3:
                hits[key] += 1
    return {k: 100*n/REPLICATES for k, n in hits.items()}


def without(taxa, matrix, remove):
    sample = Counter(p for k, p in matrix.items() if k not in remove)
    shared, _, n = fit(taxa, sample)
    return dict(loci=sum(sample.values()), optima=n,
                unique={k: sum(sample[p] for p in pats) for k, pats in shared.items()})


def nearby(events, name):
    windows = defaultdict(list)
    with (HERE.parent/'references'/name).open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            for g, prefix in [('droYak2', 'yak_'), ('droEre1', 'ere_')]:
                windows[g, row[prefix+'contig']].append(
                    (int(row[prefix+'start'])-50000, int(row[prefix+'end'])+50000))
    return {k for k, calls in events.items() for g, r in calls.items()
            if any(int(r['start']) <= y and int(r['end']) >= x
                   for x,y in windows[g,r['contig']])}


def components(tracks, matrix, radius):
    # Reuse the alpha.7 linkage rule, extending ends to vary the radius.
    projected = {c: [(x, y+radius-linkage.GAP, k) for x, y, k in intervals]
                 for c, intervals in tracks.items()}
    return linkage.components(matrix, projected)


def all_sides(taxa):
    for size in range(2, len(taxa)//2+1):
        for side in combinations(taxa, size):
            if 2*size < len(taxa) or min(taxa) in side:
                yield ','.join(side)


def evaluate(events, out, outgroup=OUT):
    taxa = tuple(sorted((set(TAXA)-{OUT}) | ({outgroup} if outgroup else set())))
    tracks, arms = defaultdict(list), defaultdict(set)
    matrix = {}
    for k, calls in sorted(events.items()):
        p = ''.join('?' if g not in calls else str(int(calls[g]['start'] != calls[g]['end'])) for g in taxa)
        if not _possible(p):
            continue
        matrix[k] = p
        for g, row in calls.items():
            if g in taxa:
                tracks[g, row['contig']].append((int(row['start']), int(row['end']), k))
                if g == 'dm6':
                    arms[row['contig']].add(k)
    out.mkdir(parents=True)
    write_table(out/'matrix.tsv', [('locus_id', *taxa)]+[(k, *v) for k,v in matrix.items()])
    counts = Counter(matrix.values())
    shared, best, n = fit(taxa, counts)
    check, stats = infer(taxa, counts)
    if (n != stats['optimal_trees'] or best != stats['compatible_loci'] or
            set(shared) != {','.join(sorted(side)) for side in check}):
        raise ValueError('compatibility cross-check failed')
    drops = {'arm_'+arm: without(taxa, matrix, ids) for arm, ids in sorted(arms.items())}
    for label, name in [('priority', 'priority.tsv'), ('previous', 'candidates.tsv')]:
        drops[label] = without(taxa, matrix, nearby(events, name))
    groups = {'locus': [[k] for k in matrix],
              '50kb': components(tracks, matrix, 50000),
              '500kb': components(tracks, matrix, 500000)}
    results = {key: bootstrap(taxa, matrix, blocks) for key, blocks in groups.items()}
    details = {}
    stable = set()
    for s in all_sides(taxa):
        ids = {k for k, p in matrix.items() if p in shared.get(s, [])}
        blocks = sum(bool(ids.intersection(b)) for b in groups['50kb'])
        support = {key: values.get(s, 0.) for key, values in results.items()}
        failed = [k for k, v in drops.items() if k != 'previous' and v['unique'].get(s, 0) < 3]
        passed = (blocks >= 3 and min(support[k] for k in ('locus', '50kb')) >= 70 and not failed)
        if passed:
            stable.add(frozenset(s.split(',')))
        details[s] = dict(in_consensus=s in shared, unique=sorted(ids), blocks=blocks, pct=support,
                          jackknife_failures=failed, stable=passed)
    result = dict(taxa=taxa, full=stats, outgroup_calls=sum(outgroup in events[k] for k in matrix),
                  drops=drops, patterns=counts, units={k: len(v) for k,v in groups.items()},
                  seed=SEED, replicates=REPLICATES, splits=details)
    (out/'summary.json').write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    write_table(out/'blocks.tsv', [('block', 'locus_id')]+[(n, k) for n, b in enumerate(groups['50kb'], 1) for k in b])
    pct = {s: details[','.join(sorted(s))]['pct']['locus'] for s in stable}
    # Never root an unobserved taxon on the diagram.
    root = outgroup if result['outgroup_calls'] else None
    (out/'tree.nwk').write_text(newick(taxa, stable, pct, root)+'\n')
    svg = tree_svg(taxa, stable, pct, root)
    svg = svg.replace('Shared insertions', 'Untyped indels').replace('shared insertion', 'untyped indel')
    (out/'tree.svg').write_text(svg)
    return result


def run(args):
    events = read([args.calls])
    if args.projections:
        observed = read([args.projections])
        targets = [OUT] if args.original else [OUT]+EXTRA
    else:
        targets = [OUT, None]
    args.output.mkdir(parents=True)
    with (args.output/'results.tsv').open('w') as f:
        print('panel', 'loci', 'observed_outgroup', 'optima', 'split', 'in_consensus', 'unique',
              'blocks', 'locus_pct', 'block_pct', 'wide_pct', 'without14', 'without134',
              'arm_failures', 'stable', sep='\t', file=f)
        for target in targets:
            name = target or 'ingroup'
            data = events
            if args.projections:
                data = {k: {g:r for g,r in calls.items() if g != OUT} for k,calls in events.items()}
                for k in data:
                    if target in observed.get(k, {}):
                        data[k][target] = observed[k][target]
            for subset in (['all', 'observed'] if target else ['all']):
                group = data if subset == 'all' else {k:d for k,d in data.items() if target in d}
                label = name+'_'+subset
                res = evaluate(group, args.output/label, target)
                for s, row in res['splits'].items():
                    print(label, res['full']['informative_loci'], res['outgroup_calls'],
                          res['full']['optimal_trees'], s, int(row['in_consensus']), len(row['unique']),
                          row['blocks'], *row['pct'].values(),
                          *(res['drops'][g]['unique'].get(s,0) for g in ('priority','previous')),
                          sum(g.startswith('arm_') for g in row['jackknife_failures']), int(row['stable']),
                          sep='\t', file=f)
                f.flush()


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--calls', type=Path, required=True)
    p.add_argument("--original", action="store_true")
    p.add_argument('--projections', type=Path)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args())

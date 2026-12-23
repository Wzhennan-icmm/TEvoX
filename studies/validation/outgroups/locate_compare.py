#!/usr/bin/env python3
"""Compare alpha.10 rules to local and distal calls, without fitting a tree."""
import argparse
import csv
from pathlib import Path


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    records = {(r['genome_id'],r['locus_id']):r for r in rows}
    if len(records) != len(rows):
        raise ValueError(f'duplicate projections in {path}')
    return records


def concordant(old, new):
    if any(old[key] != new[key] for key in ('state','strand','contig')):
        return False
    return max(abs(int(old[key])-int(new[key])) for key in ('start','end')) <= 8


def run(baseline, results, output, fixed=False):
    old15 = baseline/('locate-fixed' if fixed else 'project-final')
    old11 = baseline/('locate-fixed-k11' if fixed else 'outer-calls')
    inputs = {
        'k15': (old15, results/'locate-k15', ['droAna2']),
        'k11': (old11, results/'locate-k11', ['droAna2']),
        'main': (old15, results, ['droAna2','eugracilis','takahashii','ficusphila',
                                 'suzukii','biarmipes','elegans'])
    }
    with output.open('x') as out:
        print('setting','target','panel','method','total','joined','full','vs_cross',
              'agree_cross','vs_matching','agree_matching',sep='\t',file=out)
        for setting, (old, new, names) in inputs.items():
            tables = {
                'cross': read(old/'calls.tsv'), 'matching': read(old/'matching.tsv'),
                'local': read(new/'locate/calls.tsv'), 'distal': read(new/'locate-distal/calls.tsv')
            }
            if any(tables['local'].get(k) != v for k,v in tables['distal'].items()):
                raise ValueError('distal call not in local panel')
            for g in names:
                for prefix in ('S','G'):
                    for method, calls in tables.items():
                        keys = {k for k in calls if k[0] == g and k[1].startswith(prefix)}
                        j = sum(calls[k]['state']=='J' for k in keys)
                        comparisons = []
                        for ref in ('cross','matching'):
                            shared = keys & tables[ref].keys()
                            agree = sum(concordant(calls[k], tables[ref][k]) for k in shared)
                            comparisons.extend([len(shared),agree])
                        print(setting,g,prefix,method,len(keys),j,len(keys)-j,*comparisons,
                              sep='\t',file=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('baseline','results','output'):
        parser.add_argument(arg, type=Path)
    parser.add_argument('--fixed', action='store_true', help='compare against corrected reader output')
    run(**vars(parser.parse_args()))

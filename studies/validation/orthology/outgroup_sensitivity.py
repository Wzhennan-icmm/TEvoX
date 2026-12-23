#!/usr/bin/env python3
"""Refit trees after masking only new outgroup observations selected by external audits."""
import argparse
import csv
import json
from pathlib import Path
from resample import examine


def read(path):
    with path.open() as f:
        return {r['locus_id']: r for r in csv.DictReader(f, delimiter='\t')
                if r.get('informative', '1') == '1'}


def run(args):
    folder = args.compare
    sites = read(folder/'replicate.tsv')
    metadata = json.loads((folder/'replicate.json').read_text())
    outer = read(args.neighborhood)
    direct = read(args.blast)
    names = list(next(iter(sites.values())))[1:-1]
    idx = names.index('droAna2')
    if len(outer) != 13 or outer.keys() != direct.keys():
        raise ValueError('different outgroup audits')
    patterns = {lid: ''.join(row[g] for g in names) for lid, row in sites.items()}
    for lid, r in outer.items():
        if patterns[lid] != r['pattern'] or patterns[lid][idx] != '0':
            raise ValueError('inconsistent outgroup site')
    tests = {
        'without_two_sided_conflicts': {k for k, r in outer.items() if r['result'] != 'CONFLICT'},
        'without_any_conflicts': {k for k, r in outer.items()
                                  if 'CONFLICT' not in (r['result'], r['L_status'], r['R_status'])},
        'neighborhood_matches_only': {k for k, r in outer.items() if r['result'] == 'MATCH'},
        'blast_near_join_only': {k for k, r in direct.items() if r['result'] == 'NEAR_JOIN'},
        'none': set(),
    }
    report = {}
    for name, keep in tests.items():
        reduced = patterns.copy()
        for lid in outer.keys()-keep:
            row = patterns[lid]
            row = row[:idx]+'?'+row[idx+1:]
            if '0' not in row:
                del reduced[lid]
            else:
                reduced[lid] = row
        outcome = examine(names, reduced, metadata['loci'])[0]
        if name == 'none' and outcome != metadata['masking']['outgroup']:
            raise ValueError('full mask differs from control')
        report[name] = dict(kept=sorted(keep), **outcome)
    with args.output.open('x') as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write('\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('compare', 'neighborhood', 'blast', 'output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    run(parser.parse_args())

#!/usr/bin/env python3
"""Trace every informative character to pre-merge member IDs and new calls."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path


def rows(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter='\t')


def trace(args):
    sites = {r['locus_id']: r for r in rows(args.sites)}
    names = list(next(iter(sites.values())))[1:-1]
    added = defaultdict(set)
    for r in rows(args.changes):
        if r['locus_id'] in sites:
            added[r['locus_id']].add(r['genome_id'])
    occupied, labels = {}, {}
    for r in rows(args.states):
        lid, name = r['locus_id'], r['genome_id']
        if lid not in sites:
            continue
        if (lid, name) in occupied:
            raise ValueError('duplicate genome/locus cell')
        state = r['state']
        call = ('?' if r['claimable'] != 'true' else
                {'PRESENT_ANNOTATED': '1', 'PRESENT_UNANNOTATED': '1',
                 'EMPTY_SITE_CONFIRMED': '0'}.get(state, '?'))
        if sites[lid][name] != call or (r['claimability_reason'] == 'BILATERAL_CHAIN') != (name in added[lid]):
            raise ValueError('matrix, changes and states disagree')
        occupied[lid, name] = r
        if state == 'PRESENT_ANNOTATED':
            labels[name, r['member_ids']] = []
    for r in rows(args.members):
        key = r['genome_id'], r['merged_id']
        if key in labels:
            labels[key].append((r['member_id'], r['family'], int(r['group_size'])))
    with args.output.open('x', newline='') as out:
        write = csv.writer(out, delimiter='\t', lineterminator='\n').writerow
        write([*next(iter(sites.values())), 'new_calls', 'families', 'original_members',
               'merged_groups', 'positions'])
        for lid, site in sites.items():
            families, members, merged, positions = set(), [], [], []
            for name in names:
                r = occupied[lid, name]
                if site[name] != '?':
                    positions.append(f"{name}/{r['contig']}:{r['start']}-{r['end']}")
                if r['state'] != 'PRESENT_ANNOTATED':
                    continue
                pieces = labels[name, r['member_ids']]
                if not pieces or any(n != len(pieces) for _, _, n in pieces):
                    raise ValueError('fragment map is incomplete')
                if len(pieces) > 1:
                    merged.append(name+'/'+r['member_ids'])
                for member, family, _ in pieces:
                    members.append(name+'/'+member)
                    families.add(family)
            write([*site.values(), ','.join(sorted(added[lid])) or '.', ','.join(sorted(families)),
                   ','.join(members), ','.join(merged) or '.', ','.join(positions)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('sites', 'states', 'changes', 'members', 'output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    trace(parser.parse_args())

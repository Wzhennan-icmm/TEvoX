#!/usr/bin/env python3
"""Report additional, non-propagating two-path candidates after tevox-multihop."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import tevox_bridge as bridge
import tevox_multihop as multi

VERSION = '0.5.0-alpha.16'


def relay(row, prior, groups, tracks):
    """Two unrelated matches with ordered returns, no contradictory evidence."""
    if any(t['three']=='CONFLICT' for t in tracks.values()):
        return 'CONFLICT', ()
    lid = row['locus_id']
    mids = multi.names(row['intermediates'])
    if not mids.issubset(tracks):
        raise ValueError('missing intermediate audit at '+lid)
    parents = multi.names(row['immediate'])
    if not parents <= mids:
        raise ValueError('incomplete ancestry')
    matched = {g for g in mids if tracks[g]['three']=='MATCH'}
    paths = {}
    for g in sorted(parents & matched):
        p = prior[lid, g]
        via = multi.names(p['intermediates'])
        if not via <= mids:
            raise ValueError('missing upstream reference at '+lid)
        if multi.complete(p, prior, matched):
            paths[g] = {groups[s] for s in via | {g}}
    for a,b in combinations(paths, 2):
        if paths[a].isdisjoint(paths[b]):
            return 'REVIEW', (a,b)
    return 'FEW_DISJOINT', ()


def run(root, grouping, out):
    groups = {}
    for r in bridge.rows(grouping, ['genome_id','group_id']):
        g = r['genome_id']
        if g in groups:
            raise ValueError('duplicate group assignment')
        groups[g] = r['group_id']
    if not (root/'calls.tsv').is_file():
        raise ValueError('need a complete tevox-multihop run')
    prior = {}
    for r in bridge.rows(root/'stage1/coordinates.tsv', ['locus_id','genome_id']):
        prior[r['locus_id'],r['genome_id']] = dict(locus_id=r['locus_id'],depth=1,intermediates='.',immediate='.')
    audit, extra, n = [], [], 1
    while (root/f'stage{n}').is_dir():
        stage = root/f'stage{n}'
        assignments = {r['genome_id']:r['group_id']
                       for r in bridge.rows(stage/'groups.tsv',['genome_id','group_id'])}
        if assignments != {g:groups[g] for _,g in prior}:
            raise ValueError('sampling groups differ from mapping run')
        tracks = defaultdict(dict)
        for r in bridge.rows(stage/'return/tracks.tsv', ['query','ref','three']):
            if r['ref'] in tracks[r['query']]:
                raise ValueError('duplicate source track')
            tracks[r['query']][r['ref']] = r
        checks = {}
        for r in bridge.rows(stage/'return/audit.tsv', ['query','locus_id','genome_id','path','level']):
            if r['level'] != 'path':
                raise ValueError('relay expects a default path run')
            checks[r['locus_id'],r['genome_id']] = r
        for row in bridge.rows(stage/'candidates.tsv',multi.OUTPUT):
            k = row['locus_id'],row['genome_id']
            call = checks[k]
            if call['path'] != 'UNRESOLVED':
                continue
            result, legs = relay(row,prior,groups,tracks[call['query']])
            audit.append(dict(locus_id=k[0],genome_id=k[1],stage=n,
                              result=result,parents=bridge.joined(legs)))
            if legs:
                extra.append(row)
        # Only default accepted observations may enter the next stage.
        for r in bridge.rows(stage/'calls.tsv',multi.OUTPUT):
            prior[r['locus_id'],r['genome_id']] = r
        n += 1
    multi.save(out/'audit.tsv', ('locus_id','genome_id','stage','result','parents'), audit)
    multi.save(out/'candidates.tsv',multi.OUTPUT,extra)
    print(len(extra),'additional review candidates, excluded from primary calls')


def main():
    p = argparse.ArgumentParser(prog='tevox-relay', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    for name in ('run','groups','output'):
        p.add_argument('--'+name,type=Path,required=True)
    args = p.parse_args()
    if args.output.exists():
        p.error('need a new output directory')
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            stage = Path(tmp)/'extra'
            stage.mkdir()
            run(args.run,args.groups,stage)
            stage.rename(args.output)
    except (OSError,KeyError,ValueError,TypeError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()

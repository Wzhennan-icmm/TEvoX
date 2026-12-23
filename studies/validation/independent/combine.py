"""Audit the same six-genome graph with family, sequence and outgroup checks."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
from pathlib import Path
import sys

from families import coordinates, family_name
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_refine import compatible, metadata, rows, usable
import tevox_orthology as ortho


def load(path):
    with path.open() as f:
        return {r['locus_id']: r for r in csv.DictReader(f, delimiter='\t')}


def merge(args):
    out = args.output
    out.mkdir(parents=True)
    old = load(args.bundle/'evidence-strict.tsv')
    added = load(args.refined/'evidence.tsv')
    excluded = load(args.bundle/'compare/merged-strict/insertion.excluded.tsv')
    target = args.target
    verified = load(args.verified/'audit.tsv')
    extra = load(args.new/'audit.tsv')
    samples = ortho.tables(args.manifest, ('fasta','te_annotation'))
    names = sorted(samples)
    wanted = old.keys() | added.keys()
    parsed = defaultdict(dict)
    for r in rows(args.bundle/'merged-strict/states.tsv.gz', ortho.STATE_HEADER):
        if r['locus_id'] in wanted:
            parsed[r['locus_id']][r['genome_id']] = r
    features, valid = {}, set()
    for g, (fasta, bed) in samples.items():
        data = ortho.sequences(fasta)
        needed = {r[g]['member_ids'] for r in parsed.values()}
        for t in ortho.read_bed(bed, g, data):
            features[g,t.name] = t
            if t.name in needed and usable(bytes(data[t.contig][t.start:t.end])):
                valid.add((g,t.name))
        del data
    pieces = metadata(args.bundle/'merged/members.tsv', features)
    staged, decisions, projected = {}, {}, {}
    for lid in sorted(wanted):
        if lid in excluded:
            decisions[lid] = 'ORIGINAL_TREE_EXCLUSION'
            continue
        group = parsed[lid]
        keys = [(g, r['member_ids']) for g, r in group.items() if r['state']==ortho.PRESENT]
        families = sorted({features[k].family for k in keys})
        family, reason = family_name(','.join(families))
        if not family:
            decisions[lid] = reason
            continue
        if not set(keys) <= valid:
            decisions[lid] = 'BODY_QUALITY'
            continue
        if any(not compatible(pieces[u][0], pieces[v][0]) for u,v in combinations(keys,2)):
            decisions[lid] = 'CONSENSUS_DISAGREEMENT'
            continue
        cells, changed = {}, []
        for g, r in group.items():
            if r['claimable'] != 'true':
                continue
            if r['state'] not in (ortho.PRESENT, ortho.PROJECTED, ortho.EMPTY):
                continue
            state = '0' if r['state']==ortho.EMPTY else '1'
            if g == target and state == '0' and r['claimability_reason']=='BILATERAL_CHAIN':
                if verified[lid]['decision'] != 'SUPPORTED':
                    continue
            cells[g] = (state, r['contig'], int(r['start']), int(r['end']))
        if lid in added:
            pattern = ''.join(added[lid][g] for g in names)
            for (g, c), (a, b, _) in coordinates(lid, names, pattern, added[lid]['positions']):
                if g in cells or group[g]['state'] in (ortho.EMPTY, ortho.PRESENT, ortho.PROJECTED):
                    continue
                code = added[lid][g]
                if g == target and code == '0' and extra[lid]['decision'] != 'SUPPORTED':
                    continue
                cells[g] = (code, c, a, b)
                changed.append(g)
        counts = Counter(r[0] for r in cells.values())
        if counts['1'] < 2 or not counts['0']:
            decisions[lid] = 'INSUFFICIENT_CALLS'
            continue
        for g, (code, c, a, b) in cells.items():
            projected[lid,g] = (code, '.', c, a, b)
        staged[lid] = cells, keys, families, changed
    unsafe = {lid for lid,_ in ortho.collisions(projected)}
    with (out/'evidence.tsv').open('x', newline='') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        write(['locus_id', *names, 'new_calls', 'families', 'original_members', 'positions'])
        for lid, (cells, keys, labels, changed) in staged.items():
            if lid in unsafe:
                decisions[lid] = 'PLACEMENT_COLLISION'
                continue
            decisions[lid] = 'KEPT' if lid in old else 'ADDED'
            ids = [k[0]+'/'+m for k in keys for m in pieces[k][1]]
            positions = [f'{g}/{c}:{a}-{b}' for g, (_, c, a, b) in sorted(cells.items())]
            write([lid, *(cells[g][0] if g in cells else '?' for g in names),
                   ','.join(sorted(changed)) or '.', ','.join(labels), ','.join(ids), ','.join(positions)])
    report = dict(counts=Counter(decisions.values()), decisions=decisions)
    (out/'decisions.json').write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(report['counts'])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('bundle','verified','refined','new','manifest','output'):
        p.add_argument('--'+name, required=True, type=Path)
    p.add_argument('--target', default='droAna2')
    merge(p.parse_args())

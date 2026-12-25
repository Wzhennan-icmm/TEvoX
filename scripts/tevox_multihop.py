#!/usr/bin/env python3
"""Project and reciprocally verify a sequence of nonoverlapping reference panels."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import tevox_bridge as bridge
import tevox_bridge_check as check
import tevox_locate as loc

VERSION = '0.5.0-alpha.22'
OUTPUT = bridge.COLUMNS + ('stage', 'immediate', 'depth')


def names(value):
    return set() if value == '.' else set(value.split(','))


def save(path, columns, records):
    with path.open('w', newline='') as stream:
        out = csv.DictWriter(stream, fieldnames=columns, delimiter='\t',
                             extrasaction='ignore', lineterminator='\n')
        out.writeheader()
        out.writerows(records)


def configure(args):
    groups = {}
    for row in bridge.rows(args.groups, ['genome_id', 'group_id']):
        g = bridge.check_name(row['genome_id'])
        if g in groups:
            raise ValueError('duplicate group assignment for '+g)
        groups[g] = bridge.check_name(row['group_id'])
    # Validate the external seed panel exactly as for a single hop.
    direct, _, _, _, _, _ = bridge.panel(args)
    inner = {g for _, g, _ in direct.values()}
    seeds = {}
    for r in bridge.rows(args.bridges, loc.CALL_COLUMNS):
        if r['mask'] == '.':
            seeds[r['locus_id'], r['genome_id']] = dict(
                r, intermediates='.', immediate='.', depth=1, stage=0)
    initial = {g for _, g in seeds}
    stages = [s.split(',') for s in args.stage]
    targets = [g for batch in stages for g in batch]
    if (not set(targets) <= groups.keys() or len(targets) != len(set(targets))
            or initial.intersection(targets)):
        raise ValueError('require disjoint named stages with assigned sampling groups')
    if (set(targets) != {g for g, _ in args.direct} or
            len({p.resolve() for _, p in args.direct}) != len(args.direct)):
        raise ValueError('supply distinct direct alignments for each target')
    if len(dict(args.mask)) != len(args.mask) or not set(dict(args.mask)) <= set(targets):
        raise ValueError('duplicate or unknown target mask')
    if args.fasta:
        genomes = dict(args.fasta)
        if (len(genomes) != len(args.fasta) or not inner | initial | set(targets) <= genomes.keys()
                or len({p.resolve() for p in genomes.values()}) != len(genomes)):
            raise ValueError('need distinct FASTAs including all original, seed and stage genomes')
    return seeds, groups, stages


def annotate(row, pool, groups, stage):
    """Retain immediate parents and the full transitive closure separately."""
    lid = row['locus_id']
    immediate = names(row['intermediates'])
    parents = {g: pool[lid, g] for g in immediate}
    ancestors = {g: names(p['intermediates']) for g, p in parents.items()}
    if immediate and row['direct_sources'] == '.':
        # Two observations on the same path cannot corroborate that path.
        if not any(groups[g] != groups[h] and h not in ancestors[g] and g not in ancestors[h]
                   for g in immediate for h in immediate):
            return None
    closure = immediate.union(*ancestors.values())
    depth = 1 + max((int(p['depth']) for p in parents.values()), default=0)
    return dict(row, immediate=row['intermediates'], stage=stage, depth=depth,
                intermediates=bridge.joined(closure),
                bridge_groups=bridge.joined(groups[g] for g in closure))


def complete(row, pool, matched):
    """Require a complete path of maximal depth, never a patchwork of two paths."""
    lid = row['locus_id']
    reachable = set()
    for g in sorted(names(row['intermediates']), key=lambda v: int(pool[lid, v]['depth'])):
        p = pool[lid, g]
        if g in matched and (int(p['depth']) == 1 or any(
                int(pool[lid, h]['depth']) == int(p['depth'])-1 and h in reachable
                for h in names(p['immediate']))):
            reachable.add(g)
    return int(row['depth']) == 1 or any(
        int(pool[lid, g]['depth']) == int(row['depth'])-1
        for g in names(row['immediate']) & reachable)


def stage_run(args, folder, number, targets, pool, groups):
    stage = folder / f'stage{number}'
    forward, returned = stage/'forward', stage/'return'
    forward.mkdir(parents=True)
    returned.mkdir()
    prior = {g for _, g in pool}
    # These files serve only as projection/return indices. The graph in
    # pool stays intact and is attached before any return alignment.
    index = stage/'coordinates.tsv'
    save(index, loc.CALL_COLUMNS, (pool[k] for k in sorted(pool)))
    groupfile = stage/'groups.tsv'
    check.write(groupfile, 'genome_id group_id', ((g, groups[g]) for g in sorted(prior)))
    before = args.replay / stage.name if args.replay else None
    if before and any(p.read_bytes() != (before/p.name).read_bytes() for p in (index, groupfile)):
        raise ValueError('changed intermediate panel on replay')
    direct = [(g, p) for g, p in args.direct if g in targets]
    via = [(g, before/'forward'/(g+'.bridge.paf')) for g in targets] if before else []
    fasta = [(g, p) for g, p in args.fasta if g in prior or g in targets]
    bridge.run(argparse.Namespace(
        templates=args.templates, bridges=index, groups=groupfile, direct=direct,
        mask=[(g, p) for g, p in args.mask if g in targets], via=via, fasta=fasta,
        flank=1200, threads=args.jobs), forward)
    candidates, report = {}, []
    for r in bridge.rows(forward/'calls.tsv', bridge.COLUMNS):
        k = r['locus_id'], r['genome_id']
        rec = annotate(r, pool, groups, number)
        if rec is None:
            report.append((*k, 'SINGLE_LINEAGE', '.', '.', '.'))
        else:
            candidates[k] = rec
    save(stage/'candidates.tsv', OUTPUT, candidates.values())
    check.verify(argparse.Namespace(
        templates=args.templates, calls=stage/'candidates.tsv', bridges=index,
        replay=before/'return' if before else None, level=args.level,
        fasta=[g+'='+str(p) for g, p in args.fasta], jobs=args.jobs), returned)
    hits = {}
    field = 'paired' if args.level == 'path' else args.level
    for row in bridge.rows(returned/'tracks.tsv', ('query', 'ref', field)):
        if row[field] == 'MATCH':
            hits.setdefault(row['query'], set()).add(row['ref'])
    accepted = {}
    for row in bridge.rows(returned/'audit.tsv', ('query', 'locus_id', 'genome_id', args.level)):
        k = row['locus_id'], row['genome_id']
        r = candidates[k]
        result = row[args.level]
        if result == 'SUPPORTED':
            if complete(r, pool, hits.get(row['query'], set())):
                accepted[k] = r
            else:
                result = 'BROKEN_PATH'
        report.append((*k, result, r['depth'], r['immediate'], r['intermediates']))
    check.write(stage/'audit.tsv', 'locus_id genome_id status depth immediate intermediates', sorted(report))
    save(stage/'calls.tsv', OUTPUT, accepted.values())
    print(stage.name, 'accepted', len(accepted), 'by depth',
          dict(Counter(r['depth'] for r in accepted.values())), flush=True)
    return accepted


def run(args, folder):
    pool, groups, stages = configure(args)
    output = []
    for number, targets in enumerate(stages, 1):
        accepted = stage_run(args, folder, number, targets, pool, groups)
        pool.update(accepted)
        output.extend(accepted.values())
    save(folder/'calls.tsv', OUTPUT, output)
    save(folder/'dependencies.tsv', ('locus_id', 'genome_id', 'intermediates'),
         (r for r in output if r['intermediates'] != '.'))


def main():
    p = argparse.ArgumentParser(prog='tevox-multihop', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    p.add_argument('--templates', action='append', type=Path, required=True)
    p.add_argument('--bridges', type=Path, required=True, help='independently verified first-leg calls')
    p.add_argument('--groups', type=Path, required=True, help='sampling groups for seeds and all targets')
    p.add_argument('--stage', action='append', required=True, help='comma-separated parallel targets, repeat in order')
    p.add_argument('--direct', type=loc.named, action='append', required=True, metavar='TARGET=PAF')
    p.add_argument('--mask', type=loc.named, action='append', default=[], metavar='TARGET=BED')
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--fasta', type=loc.named, action='append', default=[], metavar='GENOME=FASTA')
    src.add_argument('--replay', type=Path, help='reuse stage PAFs and coordinate indices')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--level', choices=('path','three','four'), default='path')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.jobs < 1 or args.output.exists():
        p.error('use positive jobs and a new output directory')
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            folder = Path(tmp)/'result'
            folder.mkdir()
            run(args, folder)
            folder.rename(args.output)
    except (OSError, ValueError, TypeError, KeyError, csv.Error, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()

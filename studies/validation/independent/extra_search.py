#!/usr/bin/env python3
"""Exploratory genome-wide search for candidate empty sites absent from alpha.7."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_junctions import diverse, locate
from tevox_orthology import COMPLEMENT, sequences


GENOMES = ['dm6', 'droAna2', 'droEre1', 'droSec1', 'droSim1', 'droYak2']
FLAGS = '-x asm20 -k13 -w7 -m35 -n3 -s60 -p0.65 -N5 -c --eqx -t1'.split()


def rows(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter='\t')


def write(path, records):
    records = list(records)
    with path.open('x', newline='') as f:
        if records:
            w = csv.DictWriter(f, delimiter='\t', fieldnames=list(records[0]), lineterminator='\n')
            w.writeheader()
            w.writerows(records)


def candidates(states, members):
    metadata = {}
    for row in rows(members):
        key = row['genome_id'], row['merged_id']
        lo, hi = int(row['consensus_start']), int(row['consensus_end'])
        family = row['family']
        prev, a, b = metadata.get(key, (family, lo, hi))
        if family != prev:
            raise ValueError('family conflict within a joined record')
        metadata[key] = family, min(lo, a), max(hi, b)
    result = {}
    for lid, group in groupby(rows(states), key=lambda r: r['locus_id']):
        cells = {r['genome_id']: r for r in group}
        if sorted(cells) != GENOMES:
            raise ValueError('expected the original six samples')
        called = {g: r for g, r in cells.items() if r['claimable'] == 'true'}
        if any(r['state'] == 'EMPTY_SITE_CONFIRMED' for r in called.values()):
            continue
        present = {g: r for g, r in called.items() if r['state'].startswith('PRESENT_')}
        if not 2 <= len(present) < 6:
            continue
        direct = {g: metadata[g, r['member_ids']] for g, r in present.items()
                  if r['state'] == 'PRESENT_ANNOTATED'}
        families = {r[0] for r in direct.values()}
        if len(families) != 1 or families & {'DNAREP1_DM', '.', 'Unknown', 'unknown', ''}:
            continue
        if len(direct) >= 2:
            common = min(r[2] for r in direct.values()) - max(r[1] for r in direct.values())
            if 2*common < max(b-a for _, a, b in direct.values()):
                continue
            panel, sources = 'multi', list(direct)
        elif len(present) == 2:
            panel, sources = 'single', list(present)
        else:
            continue
        pattern = ''.join('+' if g in direct else '1' if g in present else '?' for g in GENOMES)
        result[lid] = dict(family=next(iter(families)), panel=panel, pattern=pattern,
                           sources={g: present[g] for g in sources}, targets=sorted(cells.keys()-present.keys()))
    return result


def queries(loci, genomes, out):
    requests = defaultdict(list)
    for lid, rec in loci.items():
        for g, row in rec['sources'].items():
            requests[g].append((lid, row))
    strings = {}
    with (out/'multi.fa').open('wb') as multi, (out/'single.fa').open('wb') as single:
        for g in GENOMES:
            seq = sequences(genomes[g][0])
            for lid, r in requests[g]:
                a, b = int(r['start']), int(r['end'])
                contig = seq[r['contig']]
                if b-a < 60 or a < 600 or b+600 > len(contig):
                    continue
                window = bytes(contig[a-600:b+600])
                if b'N' in window:
                    continue
                strings[lid, g] = window
                f = multi if loci[lid]['panel'] == 'multi' else single
                f.write(('>'+lid+'_'+g+'\n').encode()+window[:600]+window[-600:]+b'\n')
            del seq
    return strings


def project(p):
    # A fused query is 1,200 bp. The junction is cut 600 on either strand.
    q = int(p[2]) if p[4] == '+' else 1200-int(p[3])
    t = int(p[7])
    path = next(tag[5:] for tag in p[12:] if tag.startswith('cg:Z:'))
    hits, paired, same = [[], []], [0, 0], [0, 0]
    for length, op in re.findall(r'(\d+)([IX=D])', path):
        n = int(length)
        if op in '=X':
            for side, (a, b) in enumerate(((450, 600), (600, 750))):
                lo, hi = max(q, a), min(q+n, b)
                if lo < hi:
                    paired[side] += hi-lo
                    same[side] += (hi-lo)*(op == '=')
                    hits[side].extend((i, t-q+600) for i in range(max(lo, 550), min(hi, 650)))
        q += n if op != 'D' else 0
        t += n if op != 'I' else 0
    if not all(hits):
        return None
    left, right = hits
    a, b = left[-1][1], right[0][1]
    lc, rc = 599-left[-1][0], right[0][0]-600
    da, db = [int(median(t for i, t in arm)) for arm in hits]
    return dict(contig=p[5], strand=p[4], mapq=int(p[11]), paired=min(paired),
                identity=round(min(x/y for x, y in zip(same, paired)), 3), left=a, right=b,
                left_clip=lc, right_clip=rc, median_gap=db-da)


def bed(path):
    intervals = defaultdict(list)
    with path.open() as f:
        for line in f:
            chrom, a, b, *_ = line.split('\t')
            intervals[chrom].append((int(a), int(b)))
    result = {}
    for chrom, group in intervals.items():
        starts, stops, end = [], [], 0
        for a, b in sorted(group):
            starts.append(a)
            end = max(end, b)
            stops.append(end)
        result[chrom] = (starts, stops)
    return result


def overlap(index, chrom, a, b):
    starts, ends = index.get(chrom, ([], []))
    i = bisect_left(starts, b+1)
    return i > 0 and ends[i-1] > a-1


def check(r, src, target, index):
    a, b = r['left'], r['right']
    lc, rc = r['left_clip'], r['right_clip']
    for reason, ok in [
        ('MAPQ', 20 <= r['mapq'] < 255), ('IDENTITY', r['identity'] >= .65),
        ('ANCHOR', r['paired'] >= 80), ('CLIP', max(lc, rc) <= 15),
        ('GAP', abs(b-a) <= 12 and abs(r['median_gap']) <= 20 and b-a+lc+rc <= 24),
        ('ANNOTATION', not overlap(index, r['contig'], min(a, b), max(a, b)))]:
        if not ok:
            return reason, '.', '.'
    pos = (a+b)//2
    contig = target[r['contig']]
    lo, hi = max(0, pos-1000), min(len(contig), pos+1000)
    dst = bytes(contig[lo:hi])
    rev = r['strand'] == '-'
    if rev:
        dst = dst.translate(COMPLEMENT)[::-1]
    loc = locate(src, 600, len(src)-600, dst, hi-pos if rev else pos-lo)
    if loc.reason != 'JOIN':
        return 'PASS', loc.reason, '.'
    cut = hi-loc.cut if rev else lo+loc.cut
    if overlap(index, r['contig'], cut, cut):
        return 'PASS', 'ANNOTATION', '.'
    return 'PASS', 'JOIN', cut


def alignments(args, loci, strings, genomes):
    for target, (fa, annotation) in genomes.items():
        seq = sequences(fa)
        index = bed(annotation)
        for panel in ('multi', 'single'):
            paf = args.output/(panel+'-'+target+'.paf')
            with paf.open('wb') as dest, paf.with_suffix('.log').open('w') as log:
                subprocess.run([args.minimap2, *FLAGS, str(fa), str(args.output/(panel+'.fa'))],
                               stdout=dest, stderr=log, check=True)
            with paf.open() as f:
                for line in f:
                    p = line.rstrip().split('\t')
                    if 'tp:A:P' not in p or int(p[2]) > 500 or int(p[3]) < 700:
                        continue
                    lid, source = p[0].split('_')
                    entry = loci[lid]
                    if target not in entry['targets']:
                        continue
                    r = project(p)
                    if not r:
                        continue
                    src = strings[lid, source]
                    gate, local, cut = check(r, src, seq, index)
                    yield dict(locus_id=lid, panel=panel, family=entry['family'],
                               pattern=entry['pattern'], target=target, source=source,
                               member=entry['sources'][source]['member_ids'],
                               body_diverse=int(diverse(src[600:-600])), **r,
                               gate=gate, local=local, cut=cut)
        del seq


def screen(loci, strings, examined, retained):
    groups = defaultdict(list)
    for row in examined:
        groups[row['locus_id'], row['target']].append(row)
    for lid, entry in loci.items():
        possible = [g for g in entry['sources'] if (lid, g) in strings]
        for target in entry['targets']:
            hits = groups[lid, target]
            good = [h for h in hits if h['gate'] == 'PASS']
            local = [h for h in good if h['local'] == 'JOIN']
            sources = {r['source'] for r in local}
            spread = max((h['cut'] for h in local), default=0)-min((h['cut'] for h in local), default=0)
            reason = 'CANDIDATE'
            for label, ok in [
                    ('EXCLUDED_BY_TREE', lid in retained),
                    ('FEWER_THAN_TWO_QUERIES', len(possible) >= 2),
                    ('NO_BILATERAL_HIT', hits), ('NO_NEAR_JOIN', good),
                    ('LOCAL_REJECT', local), ('ONE_SOURCE', len(sources) >= 2),
                    ('CONFLICT', len(local) == len(hits) == len(sources) and
                     len({h['contig'] for h in local}) == 1 and spread <= 20),
                    ('SIMPLE_BODY', all(h['body_diverse'] for h in local))]:
                if not ok:
                    reason = label
                    break
            yield dict(locus_id=lid, panel=entry['panel'], family=entry['family'],
                       pattern=entry['pattern'], target=target, queries=len(possible),
                       hits=len(hits), near=len(good), local=len(local), reason=reason,
                       placements=','.join(f"{h['source']}/{h['contig']}:{h['cut']}" for h in local) or '.')


def ordinary(archive, out):
    """Trace ordinary calls at nonexcluded informative loci to strict failures."""
    evidence = {}
    for mode in ('strict', 'plus'):
        evidence[mode] = {r['locus_id']: r for r in rows(archive/('evidence-'+mode+'.tsv'))
                          if 'DNAREP1_DM' not in r['families'].upper().split(',')}
    cases = evidence['plus']
    baseline = {}
    # Filter before splitting the million-row state tables.
    with gzip.open(archive/'merged-strict/states.tsv.gz', 'rt') as f:
        for line in f:
            if line.partition('\t')[0] not in cases:
                continue
            lid, g, state, *_ = line.split('\t')
            baseline[lid, g] = ('1' if state.startswith('PRESENT_') else
                                '0' if state == 'EMPTY_SITE_CONFIRMED' else '?')
    reasons = {}
    with gzip.open(archive/'fragment-strict/graph.states.tsv.gz', 'rt') as f:
        ix = f.readline().rstrip().split('\t').index('evidence')
        for line in f:
            if line.partition('\t')[0] not in cases:
                continue
            r = line.split('\t')
            reasons[r[0], r[1]] = r[ix]
    traces = []
    for lid, row in cases.items():
        changed = [g for g in GENOMES if baseline[lid, g] != row[g]]
        if not changed:
            continue
        traces.append(dict(locus_id=lid, families=row['families'], members=row['original_members'],
                           strict=''.join(baseline[lid, g] for g in GENOMES),
                           ordinary=''.join(row[g] for g in GENOMES),
                           became_informative=int(lid not in evidence['strict']),
                           changes=','.join(g+'/'+row[g]+'/'+reasons[lid, g] for g in changed)))
    write(out/'ordinary.tsv', traces)


def run(args):
    genomes = {r['genome_id']: (args.manifest.parent/r['fasta'],
                               args.manifest.parent/r['te_annotation']) for r in rows(args.manifest)}
    if sorted(genomes) != GENOMES:
        raise ValueError('expected six original genomes')
    args.output.mkdir(parents=True)
    if args.controls:
        ordinary(args.controls, args.output)
    loci = candidates(args.states, args.members)
    strings = queries(loci, genomes, args.output)
    examined = list(alignments(args, loci, strings, genomes))
    retained = {r['locus_id'] for r in rows(args.matrix)}
    write(args.output/'projections.tsv', examined)
    results = list(screen(loci, strings, examined, retained))
    write(args.output/'screens.tsv', results)
    write(args.output/'shortlist.tsv', [r for r in results if r['near']])
    summary = {}
    for panel in ('multi', 'single'):
        sample = [r for r in results if r['panel'] == panel]
        summary[panel] = dict(loci=len({r['locus_id'] for r in sample}),
                              queries=sum(loci[lid]['panel'] == panel for lid, g in strings),
                              pairs=len(sample), near_pairs=sum(r['near'] > 0 for r in sample),
                              local_pairs=sum(r['local'] > 0 for r in sample),
                              reasons=Counter(r['reason'] for r in sample))
    (args.output/'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    for field in ('manifest', 'members', 'states', 'matrix', 'output'):
        ap.add_argument('--'+field, required=True, type=Path)
    ap.add_argument('--minimap2', default='minimap2')
    ap.add_argument('--controls', type=Path, help='optional alpha.7 validation archive directory')
    run(ap.parse_args())

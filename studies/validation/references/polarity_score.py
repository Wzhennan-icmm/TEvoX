"""Require one HSP spanning both edges and agreement of both discovery genomes."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

from polarity import WIDTH, SOURCE, PANEL, records

SISTERS = ['santomea', 'teissieri', 'orena']
EXTERNAL = ['eugracilis', 'takahashii', 'suzukii', 'droAna2']
TARGETS = PANEL[:3]+SISTERS+EXTERNAL
ADDITIONAL = ['biarmipes','elegans','ficusphila']


def trace(row):
    q, chrom, n, a, b, u, v, bits, ev, query, subject = row
    n, a, b, u, v = map(int, (n,a,b,u,v))
    lo, hi = WIDTH, n-WIDTH
    if float(ev) > 1e-8 or a > lo-49 or b < hi+50:
        return None
    strand = '+' if u <= v else '-'
    step = 1 if strand == '+' else -1
    i, j = a-1, u-1 if step == 1 else u
    cuts = {lo: [], hi: []}
    paired, matches = [0]*3, [0]*3
    gaps = 0
    if len(query) != len(subject) or hi < lo:
        raise ValueError('bad HSP')
    for x,y in zip(query.upper(), subject.upper()):
        if i in cuts:
            cuts[i].append(j)
        if lo-60 <= i < hi+60:
            if y not in 'ACGT-' or x not in 'ACGT-':
                return None
            k = 0 if i < lo else 1 if i < hi else 2
            if x != '-' and y != '-':
                paired[k] += 1
                matches[k] += x == y
            elif min(abs(i-lo),abs(i-hi)) <= 24:
                gaps += 1
        i += x != '-'
        if y != '-':
            j += step
    if i != b or j != (v if step == 1 else v-1):
        raise ValueError('HSP ends disagree')
    if any(paired[k] < 40 or matches[k] < .60*paired[k] for k in (0,2)):
        return None
    if gaps > 12 or any(max(values)-min(values) > 6 for values in cuts.values()):
        return None
    start, end = sorted((max(cuts[x])+min(cuts[x]))//2 for x in (lo,hi))
    if hi > lo and (paired[1] < .80*(hi-lo) or matches[1] < .70*paired[1]
                    or not .75*(hi-lo) <= end-start <= 1.25*(hi-lo)):
        return None
    return dict(contig=chrom, strand=strand, start=start, end=end, bits=float(bits),
                left_paired=paired[0], left_matches=matches[0], right_paired=paired[2],
                right_matches=matches[2], body_length=hi-lo, body_paired=paired[1],
                body_matches=matches[1], boundary_gaps=gaps)


def supports(path):
    accepted = defaultdict(list)
    with gzip.open(path, 'rt') as f:
        for row in csv.reader(f, delimiter='\t'):
            locus, source, mode = row[0].split('.')
            hit = trace(row)
            if hit:
                accepted[locus,source].append(dict(mode=mode, **hit))
    return accepted


def distance(a,b):
    return max(abs(a[k]-b[k]) for k in ('start','end'))


def select(candidates):
    if not candidates:
        return 'NO_SPAN', None
    ordered = sorted(candidates, key=lambda r: -r['bits'])
    best = ordered[0]
    for hit in ordered[1:]:
        if hit['mode'] != best['mode']:
            return 'BOTH_FORMS', best
        if (hit['bits'] >= best['bits']-10 and (
                hit['contig'] != best['contig'] or hit['strand'] != best['strand']
                or distance(best,hit) > 25)):
            return 'COMPETITOR', best
    return best['mode'], best


def decide(a,b,parallel):
    if a[0] not in ('full', 'join') or b[0] not in ('full','join'):
        return '?'
    x,y = a[1], b[1]
    if (a[0] != b[0] or x['contig'] != y['contig'] or
            (x['strand'] == y['strand']) != parallel or distance(x,y) > 25):
        return '!'
    return 'F' if a[0]=='full' else 'J'


def directions(priority, pairs, supplement):
    with pairs.open() as f:
        by_id = {r[0]: r for r in csv.reader(f, delimiter='\t')}
    result = {}
    for lid,r in records(priority,supplement):
        flags = set()
        for k in r['pairs'].split(','):
            rec = by_id[k]
            if {rec[5],rec[12]} != set(SOURCE.values()):
                raise ValueError('carrier mismatch')
            flags.add(rec[9]==rec[16])
        if len(flags)!=1:
            raise ValueError('inconsistent carrier orientation')
        result[lid] = flags.pop()
    return result


def report(args):
    targets = ADDITIONAL if args.additional else TARGETS
    outside = ADDITIONAL if args.additional else EXTERNAL
    parallel = directions(args.priority,args.pairs,args.supplement)
    data = {g:supports(args.hits/(g+'.tsv.gz')) for g in targets}
    args.output.mkdir(parents=True)
    cols = ['contig','strand','start','end','bits','left_paired','left_matches','right_paired',
            'right_matches','body_length','body_paired','body_matches','boundary_gaps']
    with (args.output/'eligible.tsv').open('x') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        w(['id','target','source','mode',*cols])
        for g in targets:
            for (lid,source),hits in sorted(data[g].items()):
                for hit in hits:
                    w([lid,g,source,hit['mode'],*(hit[k] for k in cols)])
    tally = defaultdict(Counter)
    with (args.output/'audit.tsv').open('x') as af, (args.output/'panel.tsv').open('x') as mf:
        audit = csv.writer(af,delimiter='\t',lineterminator='\n').writerow
        matrix = csv.writer(mf,delimiter='\t',lineterminator='\n').writerow
        audit(['id','target','source','decision','eligible_hits','best_mode',*cols])
        matrix(['id',*targets,'external_full','external_join'])
        for lid, same in parallel.items():
            calls = {}
            for g in targets:
                chosen = []
                for s in SOURCE:
                    hits = data[g][lid,s]
                    decision, best = select(hits)
                    chosen.append((decision,best))
                    audit([lid,g,s,decision,len(hits),*((best or {}).get(k,'.') for k in ['mode',*cols])])
                calls[g] = decide(*chosen,same)
                tally[g][calls[g]] += 1
            matrix([lid,*calls.values(),*(sum(calls[k]==x for k in outside) for x in 'FJ')])
    (args.output/'counts.json').write_text(json.dumps(tally,sort_keys=True,indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('priority','pairs','hits','output'):
        p.add_argument('--'+name, required=True, type=Path)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--supplement',action='store_true')
    group.add_argument('--additional',action='store_true')
    report(p.parse_args())

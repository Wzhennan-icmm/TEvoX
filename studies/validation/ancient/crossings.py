"""Compare real long and short templates across external outgroups."""
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path
from indels import TAXA, fasta, masks

WIDTH = 1200
OUT = 'droAna2'
EXTRA = ['eugracilis', 'takahashii', 'ficusphila', 'suzukii', 'biarmipes', 'elegans']


def read(paths):
    events = defaultdict(dict)
    for path in paths:
        with path.open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if row['mask'] == '.':
                    events[row['locus_id']][row['genome_id']] = row
    return events


def extract(fly, out, *paths):
    events = read(paths)
    with (out/'queries.fa').open('wb') as f:
        for g in TAXA:
            if g == OUT:
                continue
            seqs = fasta(fly/(g+'.fa'))
            for key, calls in events.items():
                if g not in calls:
                    continue
                row = calls[g]
                a, b = int(row['start']), int(row['end'])
                dna = seqs[row['contig']]
                if a < WIDTH or b+WIDTH > len(dna):
                    continue
                seq = bytes(dna[a-WIDTH:b+WIDTH])
                if row['strand'] == '-':
                    seq = seq.translate(bytes.maketrans(b'ACGT', b'TGCA'))[::-1]
                f.write(f'>{key}.{g}\n'.encode()+seq+b'\n')
            del seqs


if __name__ == '__main__' and sys.argv[1] == 'extract':
    extract(*map(Path, sys.argv[2:]))


def project(row, typical):
    """Infer the interval from the net length between two mapped flank bases."""
    n, q, last, t, mq = map(int, (row[1], row[2], row[3], row[7], row[11]))
    lo, hi = WIDTH, n-WIDTH
    if not 40 <= mq < 255 or 'tp:A:P' not in row or q > lo-240 or last < hi+240:
        return
    cigar, = [s[5:] for s in row[12:] if s.startswith('cg:Z:')]
    spans = [(lo-240,lo-80), (lo-80,lo), (lo,hi), (hi,hi+80), (hi+80,hi+240)]
    matches = [0]*len(spans)
    left, right = lo-12, hi+12
    a = b = None
    for length, op in re.findall(r'(\d+)([=XID])', cigar):
        length = int(length)
        if op in '=X':
            if q <= left < q+length:
                a = t+left-q+12
            if q < right <= q+length:
                b = t+right-q-12
            if op == '=':
                for i, (x,y) in enumerate(spans):
                    matches[i] += max(0, min(y,q+length)-max(q,x))
        if op != 'D':
            q += length
        if op != 'I':
            t += length
    if q != last or t != int(row[8]):
        raise ValueError('invalid PAF')
    if a is None or b is None or min(matches[0], matches[4]) < 90 or min(matches[1], matches[3]) < 48:
        return
    state = '?'
    if abs(b-a) <= 2:
        state = 'J'
        a = b = (a+b)//2
    elif abs(b-a-typical) <= max(2, typical*.20):
        if not hi-lo or matches[2] >= .65*(hi-lo):
            state = 'F'
    return dict(contig=row[5], start=a, end=b, strand=row[4], state=state, mapq=mq,
                long=int(hi>lo), left=matches[1], right=matches[3], body=matches[2])


def consistent(hits, minimum):
    # Require support by native templates of BOTH lengths. Never turn a
    # failed projection into an observation of the shorter state.
    if len({h['state'] for h in hits}) != 1 or hits[0]['state'] == '?':
        return False
    if min(sum(h['long'] == v for h in hits) for v in [0,1]) < minimum:
        return False
    if len({(h['contig'],h['strand']) for h in hits}) != 1:
        return False
    return all(max(h[k] for h in hits)-min(h[k] for h in hits) <= 8 for k in ['start','end'])


def score(folder, merged, out, *paths, original=False):
    from statistics import median, median_low
    events = read(paths)
    known = masks(merged)
    out.mkdir(parents=True)
    with (out/'audit.tsv').open('w') as f, (out/'calls.tsv').open('w') as kept:
        cols = ['contig','start','end','strand','state','mapq','long','left','right','body']
        print('locus_id','genome_id','source',*cols,sep='\t',file=f)
        print('locus_id','genome_id',*cols[:5],'sources','strong','mask',sep='\t',file=kept)
        typical = {k: median(int(r['end'])-int(r['start']) for r in group.values()
                             if r['start'] != r['end']) for k,group in events.items()}
        for target in ([OUT] if original else [OUT]+EXTRA):
            evidence = defaultdict(dict)
            ambiguous = set()
            with gzip.open(folder/(target+'.paf.gz'), 'rt') as stream:
                for row in csv.reader(stream,delimiter='\t'):
                    key, g = row[0].split('.')
                    hit = project(row, typical[key])
                    if hit is None:
                        continue
                    if g in evidence[key]:
                        ambiguous.add(key)
                    evidence[key][g] = hit

            with (out/(target+'.ambiguous.txt')).open('w') as rejected:
                for key in sorted(ambiguous):
                    print(key, file=rejected)
            for key, sources in sorted(evidence.items()):
                # Two primary spans from one template invalidate this entire
                # outgroup call, including the matching-template analysis.
                if key in ambiguous:
                    continue
                for g, hit in sorted(sources.items()):
                    print(key,target,g,*[hit[k] for k in cols],sep='\t',file=f)
                hits = list(sources.values())
                if not consistent(hits, 1):
                    continue
                a, b = (median_low(r[k] for r in hits) for k in ['start','end'])
                if target == OUT and any(known(OUT,r['contig'],r['start']-20,r['end']+20) for r in hits):
                    continue
                h = hits[0]
                print(key,target,h['contig'],a,b,h['strand'],h['state'],','.join(sorted(sources)),
                      int(consistent(hits,2)),'.',sep='\t',file=kept)


if __name__ == "__main__" and sys.argv[1] in ("score","original"):
    score(*map(Path, sys.argv[2:]), original=sys.argv[1]=="original")

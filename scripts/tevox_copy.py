#!/usr/bin/env python3
"""Distinguish repeat copies by reciprocal, independent host-flank chains."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from typing import NamedTuple

from tevox_orthology import digest, sequences
from tevox_remap import BAD, FLANK, Region, bed, check_body, roundtrip


VERSION = '0.5.0-alpha.14'
OFFSETS = (0, 1500, 4000, 8000, 14000, 22000)
CAP = 50
OPTIONS = '-x asm5 -k15 -w7 -p0.5 -N50 -s60 -m50 -c --eqx'.split()


def tiles(assembly, intervals, path):
    """Emit disjoint tiles. Never cross a gap or query the central body."""
    with path.open('xb') as f:
        for i,r in enumerate(intervals.values()):
            seq = assembly[r.contig]
            for side in 'LR':
                for d in OFFSETS:
                    if side == 'L':
                        a,b = r.start-d-FLANK, r.start-d
                        if a < 0 or BAD.search(seq,a,r.start):
                            break
                    else:
                        a,b = r.end+d,r.end+d+FLANK
                        if b > len(seq) or BAD.search(seq,r.end,b):
                            break
                    f.write(f'>q{i}{side}{d}\n'.encode()+seq[a:b]+b'\n')


def align(args, source, intervals, target, label):
    path = args.output/(label+'.paf.gz')
    with TemporaryDirectory(dir=args.output) as temp:
        query = Path(temp)/'queries.fa'
        raw = Path(temp)/'hits.paf'
        tiles(source,intervals,query)
        with raw.open('xb') as out, (args.output/'tools.log').open('ab') as log:
            if query.stat().st_size:
                subprocess.run([args.minimap2,*OPTIONS,'-t',str(args.threads),str(target.resolve()),
                                str(query.resolve())],stdout=out,stderr=log,check=True)
        with raw.open('rb') as src, gzip.open(path,'xb',compresslevel=2) as out:
            for line in src:
                out.write(line)


def gaps(assembly,path):
    """Store all non-ACGT runs for sequence-free replay of target paths."""
    pattern = re.compile(b'[^ACGT]+')
    with gzip.open(path,'xt',compresslevel=2) as f:
        for name,seq in assembly.items():
            for m in pattern.finditer(seq):
                print(name,m.start(),m.end(),sep='\t',file=f)


class Hit(NamedTuple):
    contig: str
    strand: str
    boundary: int
    start: int
    end: int
    matches: int
    mapq: int
    primary: bool


def parse(row, left, offset):
    """Estimate the source boundary from a tile, allowing clipped ends."""
    size,x,y = map(int,row[1:4])
    sign = row[4]
    n,a,b,score,span,mq = map(int,row[6:12])
    if (size!=FLANK or sign not in ('+','-') or not 0<=x<y<=size or not 0<=a<b<=n
            or not 0<=score<=min(span,b-a,y-x) or not 0<=mq<=255):
        raise ValueError('inconsistent tile alignment')
    clip = size-y if left else x
    if y-x < .8*size or not span or score < .90*span or (not offset and clip>8):
        return None
    high = left == (sign=='+')
    edge = b+clip+offset if high else a-clip-offset
    return Hit(row[5],sign,edge,a,b,score,mq,'tp:A:P' in row[12:])


def read_hits(path):
    table = defaultdict(list)
    with gzip.open(path,'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            key = re.fullmatch(r'q([0-9]+)([LR])([0-9]+)',row[0])
            if not key or len(row)<12 or int(key[3]) not in OFFSETS:
                raise ValueError('unexpected query in tile PAF')
            # Include rejected hits in the cap, too. A truncated list cannot
            # establish uniqueness simply because other hits were filtered.
            table[int(key[1]),key[2],int(key[3])].append(parse(row,key[2]=='L',int(key[3])))
    return table


def read_gaps(path):
    result = defaultdict(list)
    with gzip.open(path,'rt') as f:
        for c,a,b in csv.reader(f,delimiter='\t'):
            result[c].append((int(a),int(b)))
    return result


def continuous(mask, hit, boundary):
    gaps = mask.get(hit.contig,())
    a,b = min(hit.start,boundary),max(hit.end,boundary)
    j = bisect_left(gaps,(b,))
    return not j or gaps[j-1][1]<=a


def same(a,b,tolerance=10):
    return (a.contig==b.contig and a.strand==b.strand and abs(a.boundary-b.boundary)<=tolerance)


def ranked(hits):
    return sorted((h for h in hits if h is not None),
                  key=lambda h:(h.matches,h.primary,h.mapq,h), reverse=True)


def unique(hits):
    if not hits:
        return None
    best = hits[0]
    if (best.primary and 30<=best.mapq<=254 and
            all(same(best,h) or h.matches<.95*best.matches for h in hits[1:])):
        return best
    return None


class Side(NamedTuple):
    status: str
    hit: Hit = None
    candidates: int = 0
    distal: tuple = ()
    unique: tuple = ()


def chain(table, idx, side, mask):
    """Resolve one edge by distal synteny, never using the expected body length."""
    raw = table.get((idx,side,0),())
    if len(raw)>=CAP:
        return Side('CAPPED')
    near = ranked(raw)
    if not near:
        return Side('NO_NEAR')
    leads = [h for h in near if h.matches>=.9*near[0].matches and continuous(mask,h,h.boundary)]
    if not leads:
        return Side('NEAR_GAP')
    tiles_by_offset = {}
    for d in OFFSETS[1:]:
        raw = table.get((idx,side,d),())
        if not raw or len(raw)>=CAP:
            continue
        hits = ranked(raw)
        if hits:
            tiles_by_offset[d] = (hits,unique(hits))
    possibilities = []
    for edge in leads:
        supported, distinct = [], []
        reason = None
        for d,(hits,anchor) in tiles_by_offset.items():
            # A primary, well-separated distal placement outside the chain
            # contradicts it. Several weak hits never count as unique.
            concordant = [
                h for h in hits if h.matches>=.95*hits[0].matches
                and same(edge,h,100+.02*d) and continuous(mask,h,edge.boundary)]
            if anchor and anchor not in concordant:
                reason = 'CONFLICT'
                break
            if concordant:
                supported.append(d)
            if anchor:
                distinct.append(d)
        if not reason:
            reason = ('TOO_FEW' if len(supported)<2 else
                      'NONUNIQUE' if not distinct else 'OK')
        possibilities.append(Side(reason,edge,len(leads),tuple(supported),tuple(distinct)))
    winners = [v for v in possibilities if v.status=='OK']
    if not winners:
        return max(possibilities,key=lambda v:(v.status!='CONFLICT',len(v.distal),len(v.unique)))
    if any(not same(a.hit,b.hit) for i,a in enumerate(winners) for b in winners[i+1:]):
        return Side('COMPETITOR',None,len(leads))
    return winners[0]


def project(table,i,mask):
    left,right = sides = tuple(chain(table,i,s,mask) for s in 'LR')
    if left.status!='OK' or right.status!='OK':
        issues = [k+'_'+p.status for k,p in zip('LR',sides) if p.status!='OK']
        return None,','.join(issues),sides
    a,b = left.hit,right.hit
    if (a.contig,a.strand)!=(b.contig,b.strand):
        return None,'DISCORDANT',sides
    x,y = (a.boundary,b.boundary) if a.strand=='+' else (b.boundary,a.boundary)
    if x>=y:
        return None,'NO_ORDER',sides
    return Region(a.contig,x,y,a.strand),'OK',sides


def placements(folder,label,intervals):
    hits = read_hits(folder/(label+'.paf.gz'))
    mask = read_gaps(folder/(label+'.gaps.gz'))
    if any(i>=len(intervals) for i,_,_ in hits):
        raise ValueError('PAF query absent from interval set')
    return {name:project(hits,i,mask) for i,name in enumerate(intervals)}


def collisions(regions):
    """Veto redundant IDs covering almost the same source/target interval."""
    grouped = defaultdict(list)
    for name,r in regions.items():
        grouped[r.contig].append((r.start,r.end,name))
    veto = set()
    for seq in grouped.values():
        seq.sort()
        for i,(a,b,name) in enumerate(seq):
            for j in range(i+1,len(seq)):
                x,y,other = seq[j]
                if x>=b:
                    break
                if 5*(min(b,y)-x)>=4*max(b-a,y-x):
                    veto.update((name,other))
    return veto


def finalize(intervals,forward,checks,reverse,out):
    results = {}
    overlaps = collisions(intervals)
    mapped = {}
    for name,old in intervals.items():
        hit,reason,_ = forward[name]
        identity = '.'
        back = None
        if hit:
            identity,reason = checks[name]
            if reason=='OK':
                back,why,_ = reverse[name]
                reason = roundtrip(old,hit,back) if back else 'RETURN_'+why
                if reason=='PASS':
                    mapped[name] = hit
        results[name] = [*old[:3],*(hit or ['.']*4),identity,*(back or ['.']*4),reason]
    repeated = collisions(mapped)
    for name in mapped:
        if name in repeated:
            results[name][-1] = 'TARGET_COLLISION'
        elif name in overlaps:
            results[name][-1] = 'SOURCE_COLLISION'
    with (out/'audit.tsv').open('x',newline='') as f:
        write = csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        write('locus_id source_contig source_start source_end contig start end strand identity '
              'back_contig back_start back_end back_strand status'.split())
        for name,row in results.items():
            write([name,*row])
    with (out/'chains.tsv').open('x',newline='') as f:
        write = csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        write('locus_id direction side status contig strand boundary matches mapq primary '
              'near_candidates distal_offsets unique_offsets'.split())
        for label,group in [('forward',forward),('reverse',reverse)]:
            for name,(_,_,sides) in group.items():
                for side,info in zip('LR',sides):
                    h = info.hit
                    fields = [h.contig,h.strand,h.boundary,h.matches,h.mapq,int(h.primary)] if h else ['.']*6
                    write([name,label,side,info.status,*fields,info.candidates,
                           ','.join(map(str,info.distal)) or '.',','.join(map(str,info.unique)) or '.'])
    return Counter(row[-1] for row in results.values())


def complete(args,src,tgt,intervals,hashes):
    out = args.output
    forward = placements(out,'forward',intervals)
    checks,qualified = {},{}
    with (out/'body.tsv').open('x',newline='') as f:
        write = csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        write('locus_id contig start end strand identity status'.split())
        for name,(hit,_,_) in forward.items():
            if not hit:
                continue
            checks[name] = check_body(src,tgt,intervals[name],hit)
            write([name,*hit,*checks[name]])
            if checks[name][1]=='OK':
                qualified[name] = hit
    align(args,tgt,qualified,args.source,'reverse')
    gaps(src,out/'reverse.gaps.gz')
    reverse = placements(out,'reverse',qualified)
    if any(digest(Path(k))!=v for k,v in hashes.items()):
        raise ValueError('input changed during copy check')
    counts = finalize(intervals,forward,checks,reverse,out)
    report = dict(version=VERSION,inputs=hashes,options=OPTIONS,flank=FLANK,offsets=OFFSETS,
                  counts=counts,outputs={f.name:digest(f) for f in out.iterdir() if f.is_file()})
    (out/'run.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(dict(counts))


def run(args):
    if args.threads<1:
        raise ValueError('threads must be positive')
    hashes = {str(p.resolve()):digest(p) for p in [args.source,args.target,args.bed]}
    src,tgt = sequences(args.source),sequences(args.target)
    if not src or not tgt:
        raise ValueError('empty assembly')
    intervals = bed(args.bed,src)
    args.output.mkdir(parents=True)
    align(args,src,intervals,args.target,'forward')
    gaps(tgt,args.output/'forward.gaps.gz')
    complete(args,src,tgt,intervals,hashes)


def main():
    p = argparse.ArgumentParser(prog='tevox-copy',description=__doc__,
                                epilog='Use closely related assemblies. PASS denotes a retained interval, '
                                       'not a TE classification or an outgroup absence.')
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    for name,label in [('source','Source FASTA'),('target','Target FASTA'),
                       ('bed','Source BED4, 0-based half-open, unique IDs'),
                       ('output','New directory for audit, chains, alignments and provenance')]:
        p.add_argument('--'+name,type=Path,required=True,help=label)
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--minimap2',default='minimap2')
    args = p.parse_args()
    try:
        run(args)
    except (OSError,ValueError,KeyError,IndexError,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()

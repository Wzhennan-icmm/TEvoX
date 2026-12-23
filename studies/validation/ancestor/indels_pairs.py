"""Intersect the three control panels and verify both long alleles using the carrier alignment."""
from bisect import bisect_left,bisect_right
from collections import defaultdict, Counter
from pathlib import Path
from typing import NamedTuple
import csv
import sys


def table(path, fields, rows):
    with path.open('x', newline='') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


class Gap(NamedTuple):
    row: int
    ref: str
    chrom: str
    start: int
    end: int
    genome: str
    contig: str
    a: int
    b: int
    strand: str
    mapq: int
    inner: int
    outer: int

    @property
    def width(self):
        return self.b-self.a


def gaps(path):
    with path.open() as f:
        for n,row in enumerate(csv.reader(f,delimiter='\t'),1):
            g,c,x,y,h,d,a,b,s,mq,l,r,t,u = row
            yield Gap(n,g,c,int(x),int(y),h,d,int(a),int(b),s,int(mq),
                      min(int(l),int(r)),min(int(t),int(u)))


def orientations(y,e):
    return '+' if y.strand==e.strand else '-'


def close(a,b,limit=15):
    """Compare midpoints of compound gaps without rounding."""
    return abs(a.start+a.end-b.start-b.end)<=2*limit


def aligned(y,e,trace):
    c,a,b,s,match,l,r,f,g,mq = trace
    a,b = int(a),int(b)
    if c!=e.contig or orientations(y,e)!=s or int(mq)<40 or int(mq)>=255:
        return False
    if max(abs(a-e.a),abs(b-e.b))>15:
        return False
    if min(int(l),int(r))<55 or min(int(f),int(g))<130:
        return False
    return int(match)>=.65*max(y.width,e.width,b-a)


def same(x,y):
    return x.contig==y.contig and max(abs(x.a-y.a),abs(x.b-y.b))<=15


def reconcile(y,e,checks):
    if y.ref!=e.ref or y.chrom!=e.chrom or not close(y,e):
        return False
    if min(y.width,e.width)<.75*max(y.width,e.width):
        return False
    return len(checks)==1 and aligned(y,e,checks[0])


def collect(d):
    second=defaultdict(list)
    first=[]
    for gap in gaps(d/'gaps.tsv'):
        if gap.genome=='droYak2':
            first.append(gap)
        else:
            second[gap.ref,gap.chrom].append(gap)
    idx={}
    for k,v in second.items():
        v.sort(key=lambda g:g.start)
        idx[k]=[g.start for g in v]
    traces=defaultdict(list)
    with (d/'verify.tsv').open() as f:
        for k,*r in csv.reader(f,delimiter='\t'):
            traces[int(k)].append(r)
    rows=[]
    for y in first:
        key=y.ref,y.chrom
        coords=idx.get(key,[])
        for e in second[key][bisect_left(coords,y.start-30):bisect_right(coords,y.end+30)]:
            if reconcile(y,e,traces[y.row]):
                rows.append((y,e))
    return rows


def assemble(rows):
    """Group overlapping nominations in either carrier, reject nonunique or inconsistent tracks."""
    parent=list(range(len(rows)))
    def root(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    for side in (0,1):
        track=sorted((r[side].contig,r[side].a,r[side].b,i) for i,r in enumerate(rows))
        last=None
        for c,a,b,i in track:
            if last and c==last[0] and a<last[1]:
                parent[root(i)]=root(last[2])
                last=(c,max(b,last[1]),i)
            else:
                last=(c,b,i)
    clusters=defaultdict(list)
    for i,r in enumerate(rows):
        clusters[root(i)].append(r)
    return [sorted(v) for v in clusters.values()]


def select(cluster):
    if len({y.ref for y,e in cluster})!=len(cluster):
        return 'REUSED_CONTROL'
    if len({orientations(y,e) for y,e in cluster})>1:
        return 'ORIENTATION'
    for i,p in enumerate(cluster):
        for q in cluster[i+1:]:
            if not all(same(x,y) for x,y in zip(p,q)):
                return 'AMBIGUOUS'
    return 'MULTIPLE' if len(cluster)>1 else 'SINGLE'


def priority(member):
    y,e=member
    return (abs(y.start+y.end-e.start-e.end),y.end-y.start+e.end-e.start,
            -min(y.inner,e.inner),-min(y.outer,e.outer),y.row)


def nominate(d):
    groups=assemble(collect(d))
    prefix="L" if (d/"extended.tsv").exists() else "U"
    for n,cluster in enumerate(sorted(groups,key=lambda v:(v[0][0].contig,v[0][0].a,v)),1):
        yield f'{prefix}{n:06d}',select(cluster),cluster


def run(d,w):
    out=[]
    for k,status,cluster in nominate(d):
        top=min(cluster,key=priority)
        for y,e in cluster:
            out.append((k,status,int((y,e)==top),y.row,e.row,y.ref,y.chrom,min(y.start,e.start),
                        max(y.end,e.end),y.strand,y.contig,y.a,y.b,e.contig,e.a,e.b,orientations(y,e)))
    table(w/'candidates.tsv','locus_id status chosen y_row e_row control chrom left right y_sense '
          'yakuba y_start y_end erecta e_start e_end sense',out)
    print('nomination',len(out),Counter(row[1] for row in out if row[2]))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

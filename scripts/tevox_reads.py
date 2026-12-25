#!/usr/bin/env python3
"""Audit an assembled interval or an interbase short junction with long reads.

Supply minimap2 PAF (-c --eqx) or a raw FASTA/FASTQ and a whole assembly.
The classifier requires the same alignment to span both host arms. Neither
the short nor long result identifies a TE family or ancestral state.
"""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

VERSION='0.5.0-alpha.22'
TARGET='id contig start end'.split()
ALIGN='query length qstart qend strand contig tlength tstart tend matches span mapq primary cigar'.split()
AUDIT=('id query molecule strand start end mapq left400 right400 left100 right100 '
       'left_gap right_gap observed wide_span body_matches result').split()
SUMMARY=('id contig start end allele evaluated spans independent plus minus '
         'opposed unresolved status').split()


def opened(path):
    return gzip.open(path,'rt') if path.suffix=='.gz' else path.open()


def table(path,fields):
    csv.field_size_limit(max(csv.field_size_limit(),8*1024*1024))
    with opened(path) as h:
        reader=csv.DictReader(h,delimiter='\t')
        if not reader.fieldnames or reader.fieldnames[:len(fields)]!=fields:
            raise ValueError('expected '+' '.join(fields))
        for r in reader:
            if None in r or not all(r[k] for k in fields):
                raise ValueError('empty or malformed row')
            yield r


def write(path,fields,rows):
    with path.open('w') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def paf(lines):
    for line in lines:
        cells=line.rstrip('\n').split('\t')
        if len(cells)<12:raise ValueError('short PAF record')
        tags={x[:2]:x[5:] for x in cells[12:] if x.startswith(('cg:Z:','tp:A:'))}
        if 'cg' not in tags or 'tp' not in tags:
            raise ValueError('need cg:Z and tp:A tags from minimap2 -c --eqx')
        yield dict(zip(ALIGN,cells[:12]+[tags['tp'],tags['cg']]))


def placements(args):
    if args.alignments:
        yield from table(args.alignments,ALIGN)
    elif args.paf:
        with opened(args.paf) as h:yield from paf(h)
    else:
        cmd=['minimap2','-x',args.preset,'-c','--eqx','-t',str(args.threads),
             '-N','10','-p','0.5',str(args.reference),str(args.reads)]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as p:
            try:yield from paf(p.stdout)
            finally:p.stdout.close()
            if p.wait():raise ValueError('minimap2 failed')


def _project(r,a,b):
    # PAF CIGAR is in ascending target order on both strands.
    q0,q1,ql,t0,t1,tl,match,span=(int(r[k]) for k in
            'qstart qend length tstart tend tlength matches span'.split())
    if not (0<=q0<q1<=ql and 0<=t0<t1<=tl and 0<=match<=span and
            r['strand'] in '+-' and len(r['strand'])==1 and 0<=int(r['mapq'])<=255):
        raise ValueError('invalid alignment coordinates')
    q,t=0,t0
    hits={}
    count=0
    columns=0
    consumed=0
    for m in re.finditer(r'([1-9][0-9]*)([=XID])',r['cigar']):
        if m.start()!=consumed:raise ValueError('use --eqx for explicit matches')
        consumed=m.end()
        n,op=int(m[1]),m[2]
        columns+=n
        if op in '=X':
            if op=='=':count+=n
            for j in range(max(t,a-400),min(t+n,b+400)):
                hits[j]=(q+j-t,op=='=')
        if op!='I':t+=n
        if op!='D':q+=n
    # minimap2 omits ambiguous bases in PAF block length.
    if (consumed!=len(r['cigar']) or t!=t1 or q!=q1-q0 or count!=match
            or span>columns):
        raise ValueError('CIGAR disagrees with PAF at '+r['query'])
    return hits,columns


def project(r,a,b):
    return _project(r,a,b)[0]


def endpoints(hits,a,b):
    left=next((i for i in range(a-1,a-10,-1) if i in hits),None)
    right=next((i for i in range(b,b+9) if i in hits),None)
    if left is None or right is None:return None
    dl,dr=a-left-1,right-b
    return dl,dr,hits[right][0]-hits[left][0]-1-dl-dr


def score(r,a,b):
    hits,columns=_project(r,a,b)
    def mapped(x,y):
        return sum(i in hits for i in range(x,y))
    def identical(x,y):
        return sum(int(hits[i][1]) for i in range(x,y) if i in hits)
    l,u=mapped(a-400,a),mapped(b,b+400)
    x,y=identical(a-100,a),identical(b,b+100)
    m=identical(a,b)
    core,wide=endpoints(hits,a,b),endpoints(hits,a-24,b+24)
    dist=core[2] if core else None
    d2=wide[2]-48 if wide else None
    mq=int(r['mapq'])
    if r['primary']!='P' or mq<30 or mq==255:state='NONUNIQUE'
    elif int(r['span'])<1000 or int(r['matches'])*10<7*columns:state='LOW_ALIGNMENT'
    elif min(l,u)<300 or min(x,y)<60:state='WEAK_ARM'
    elif not core or not wide:state='UNCERTAIN_END'
    elif a==b:
        if max(abs(dist),abs(d2))<=25:state='SHORT'
        elif d2>100:state='OPPOSING_LENGTH'
        else:state='UNRESOLVED'
    else:
        n=b-a
        if max(abs(dist-n),abs(d2-n))*5<=n and 20*m>=13*n:state='LONG'
        elif abs(d2)<=25:state='OPPOSING_LENGTH'
        else:state='UNRESOLVED'
    return [l,u,x,y,*(core or ('.','.','.')),d2 if wide else '.',m,state]


def read_group(query,groups):
    if groups is not None:
        if query not in groups:raise ValueError('missing molecule ID for '+query)
        return groups[query]
    return re.sub(r'/(?:ccs|[0-9]+_[0-9]+)$','',query)


def collapse(rows):
    # Count each molecule once, and connect both-end duplicates transitively.
    roots={}
    def find(k):
        roots.setdefault(k,k)
        while roots[k]!=k:
            roots[k]=roots[roots[k]]
            k=roots[k]
        return k
    active=[]
    for r in sorted(rows,key=lambda a:(a[4],a[5],a[1])):
        k=find(r[2])
        active=[p for p in active if r[4]-p[4]<=20]
        for p in active:
            if abs(p[5]-r[5])<=20:
                a,b=sorted((find(p[2]),find(k)))
                roots[b]=a
        active.append(r)
    components=defaultdict(list)
    for r in rows:components[find(r[2])].append(r)
    return sorted((min(g,key=lambda x:(-x[6],x[1],x[4],x[5])) for g in components.values()),
                  key=lambda x:x[1])


def summarize(k,c,a,b,rows):
    allele='LONG' if a!=b else 'SHORT'
    good=[r for r in rows if r[-1]==allele]
    kept=collapse(good)
    strands=Counter(r[3] for r in kept)
    opposed=len({r[2] for r in rows if r[-1]=='OPPOSING_LENGTH'})
    unresolved=sum(r[-1] in {'UNRESOLVED','UNCERTAIN_END'} for r in rows)
    status=('DISCORDANT' if opposed else 'SUPPORTED' if len(kept)>=3 and len(strands)==2
            else 'SPAN_ONLY' if kept else 'NO_SUPPORT')
    return [k,c,a,b,allele,len(rows),len(good),len(kept),strands['+'],strands['-'],
            opposed,unresolved,status],kept


def run(targets,alignments,dest,groups=None):
    sites={}
    by=defaultdict(list)
    for t in table(targets,TARGET):
        k,c,a,b=(t[x] for x in TARGET)
        a,b=int(a),int(b)
        if k in sites or a<0 or a>b or b-a>100000:
            raise ValueError('duplicate or invalid target '+k)
        sites[k]=c,a,b
        by[c].append((a,k))
    if not sites:raise ValueError('no targets')
    starts={}
    for c,entries in by.items():
        entries.sort()
        starts[c]=[p[0] for p in entries]
    rows=defaultdict(list)
    for r in alignments:
        c=r['contig']
        if c not in starts:continue
        lo,hi=int(r['tstart']),int(r['tend'])
        for a,k in by[c][bisect_left(starts[c],lo):bisect_right(starts[c],hi)]:
            b=sites[k][2]
            if b>hi:continue
            q=r['query']
            rows[k].append([k,q,read_group(q,groups),r['strand'],lo,hi,int(r['mapq']),
                            *score(r,a,b)])
    summary=[]
    representatives=[]
    for k,(c,a,b) in sorted(sites.items()):
        values,kept=summarize(k,c,a,b,rows[k])
        summary.append(values)
        representatives.extend(kept)
    write(dest/'alignments.tsv',AUDIT,(r for k in sorted(rows) for r in rows[k]))
    write(dest/'representatives.tsv',AUDIT,representatives)
    write(dest/'summary.tsv',SUMMARY,summary)
    return Counter(r[-1] for r in summary)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--targets',type=Path,required=True,help='TSV: '+' '.join(TARGET))
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--paf',type=Path)
    g.add_argument('--alignments',type=Path,help='replay named columns TSV[.gz]')
    g.add_argument('--reads',type=Path)
    p.add_argument('--reference',type=Path)
    p.add_argument('--preset',choices=['map-pb','map-hifi','map-ont'],default='map-pb')
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--molecules',type=Path,help='query and molecule mapping TSV')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if a.threads<=0 or bool(a.reads)!=bool(a.reference):
        p.error('use positive threads, pair --reads with --reference')
    try:
        if a.output.exists() or a.output.is_symlink():raise ValueError('choose a new directory')
        groups=None
        if a.molecules:
            groups={}
            for r in table(a.molecules,['query','molecule']):
                if r['query'] in groups:raise ValueError('duplicate query in molecule map')
                groups[r['query']]=r['molecule']
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=a.output.parent) as tmp:
            out=Path(tmp)/'results'
            out.mkdir()
            stats=run(a.targets,placements(a),out,groups)
            out.rename(a.output)
        print('Read evidence for assembled alleles only.',dict(stats))
    except (ValueError,OSError,EOFError,csv.Error) as exc:p.error(str(exc))


if __name__=='__main__':
    main()

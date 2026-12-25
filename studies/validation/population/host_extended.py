"""Measure additional disjoint 8-16 and 16-32 kb host tiles, and contig gaps."""
from collections import defaultdict
from pathlib import Path
import sys

from host_live import read,write,reference,GCF,IDS,fasta_records,FIELDS,find_targets
from host_score import load,unique,project

YAK='droYak2'


def measure(b,d):
    refs=reference(b,d)
    jobs=defaultdict(list)
    for r in read(d/'sites.tsv'):
        jobs[r['contig']].append(r)
    probes={}
    for c,seq in fasta_records(b/refs[GCF]['path']):
        for r in jobs.pop(c,[]):
            a,e=int(r['left']),int(r['right'])
            for tag,x,y in [('D',8000,16000),('E',16000,32000)]:
                probes[r['id']+'L'+tag]=seq[a-y:a-x].decode()
                probes[r['id']+'R'+tag]=seq[e+x:e+y].decode()
    write(d/'extended.tsv.gz',['assembly',*FIELDS],find_targets(YAK,b/refs[YAK]['path'],probes))
    gaps=[]
    for r in read(d/'maps.tsv.gz'):
        if r['assembly']!=YAK or not r['query'].endswith('N'):continue
        m=project(r)
        midpoint=8000
        end=int(r['length'])-midpoint
        if midpoint-1 in m:
            jobs[r['contig']].append((r,m[midpoint-1][0]+1,1,end-midpoint))
        if end in m:
            jobs[r['contig']].append((r,m[end][0],-1,end-midpoint))
    for c,seq in fasta_records(b/refs[YAK]['path']):
        for r,p,step,n in jobs.pop(c,[]):
            if r['strand']=='-':step*=-1
            start=abs(p)
            x=seq[start:start+3000] if step>0 else seq[start-3000:start][::-1]
            first=next((i for i,j in enumerate(x) if j not in b'ACGT'),len(x))
            gaps.append([r['query'][:5],c,r['strand'],start,'L' if (step>0)==(r['strand']=='+') else 'R',
                         r['qstart'],r['qend'],first,x[:n].count(b'N'),x.count(b'N')])
    write(d/'gaps.tsv','id contig strand cut side qstart qend clear_to_3000 N_interval N_3000'.split(),gaps)


def score(src,out):
    maps=load(src/'extended.tsv.gz')
    rows=[]
    for r in read(out/'junctions.tsv'):
        if r['assembly']!=YAK:continue
        for side in ('L','R'):
            for tag,x,y in [('D',8000,16000),('E',16000,32000)]:
                hits=maps[YAK,r['id']+side+tag]
                h=unique(hits)
                delta='.'
                if h and h[:2]==(r['contig'],r['strand']):
                    m=h[2]
                    mid=sorted(m)[len(m)//2]
                    cut=(int(r['start']) if side=='L' else int(r['end'])) if r['strand']=='+' else (
                        -int(r['end']) if side=='L' else -int(r['start']))
                    delta=m[mid][0]-mid-(-y if side=='L' else x)-cut
                rows.append([r['id'],side,x,y,len(hits),h[0] if h else '.',delta,
                             int(delta!='.' and abs(delta)<=y//10)])
    write(out/'extension.tsv','id side near far hits contig delta coherent'.split(),rows)


if __name__=='__main__':
    {'measure':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

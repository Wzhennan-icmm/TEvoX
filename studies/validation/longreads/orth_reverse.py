"""Remap independent observed arms from every preliminary placement."""
from collections import defaultdict
from pathlib import Path
import hashlib
import sys
from orth_map import read,write,GCF,W,reference,extract,align,rc
from orth_extra import PAIR


def source(d):
    family={r['locus_id']:r for r in read(d/'family_sites.tsv')}
    sites={r['locus_id']:dict(r,assembly=GCF) for r in read(d/'sites.tsv')}
    return {**family,**sites}


def directions(d):
    meta=source(d)
    for file in ('coordinates.tsv','extra.tsv'):
        for row in read(d/file):
            if row['allele'] in ('SHORT','LONG'):
                x=meta[row['locus_id']]
                yield x['assembly'],row


def measure(b,d):
    jobs=defaultdict(lambda:defaultdict(list))
    for t,row in directions(d):
        jobs[row['assembly']][row['contig']].append((t,row))
    probes=defaultdict(dict)
    meta=[]
    for name,group in jobs.items():
        for c,s,(t,row) in extract(reference(b,name),group):
            x,y=int(row['start']),int(row['end'])
            a,u=max(0,x-W),min(len(s),y+W)
            q=s[a:u].decode()
            if row['strand']=='-':q=rc(q)
            valid=int(x-W>=0 and y+W<=len(s) and not set(q[W-12:len(q)-W+12])-set('ACGT'))
            digest=hashlib.sha256(q.encode()).hexdigest()
            k=row['locus_id']
            meta.append([k,name,t,x,y,digest,valid])
            if valid:
                probes[t][k+'_'+name+'_L']=q[:W]
                probes[t][k+'_'+name+'_R']=q[-W:]
    write(d/'quality.tsv','locus_id assembly source start end sha256 valid'.split(),sorted(meta))
    for t in PAIR:align(b,t,probes[t],d/('reverse_'+t+'.tsv.gz'))


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))

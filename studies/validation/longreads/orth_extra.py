"""Reciprocal transfer of the cross-species core search and host-context comparisons."""
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
from orth_map import GCF,read,write,W,extract,reference,align,rc
from orth_project import qualified,check,COLUMNS

PAIR=[GCF,'santomea']
TAGS=[GCF,'santomea','teissieri','GCF_003286155.1','GCA_047116545.1','orena','GCA_047112585.1']


def covered(b,d):
    src=b/'a22/family/bundle/candidates.tsv'
    sites=[]
    queries={}
    wings={}
    for t in PAIR:
        jobs=defaultdict(list)
        for r in read(src):
            if r['assembly']==t.split('.')[0] and r['state']=='FULL':
                jobs[r['contig']].append(r)
        for c,s,r in extract(reference(b,t),jobs):
            k=r['id']
            a,u=int(r['start'])-1,int(r['end'])+1
            x=s[a-W:u+W].decode()
            if len(x)!=W*2+u-a:raise ValueError('truncated context')
            valid=x[W-1:W+1]==x[-W-1:-W+1] and not set(x)-set('ACGT')
            sites.append([k,t,c,a,u,r['strand'],int(valid)])
            y=x if r['strand']=='+' else rc(x)
            wings[k+'L']=y[:W-1]
            wings[k+'R']=y[-W+1:]
            if valid:
                queries.update({k+'L':x[:W],k+'R':x[-W:],k+'N':x,k+'J':x[:W]+x[-W:]})
    write(d/'family_sites.tsv','locus_id assembly contig first second strand valid'.split(),sorted(sites))
    with TemporaryDirectory(dir=d.parent) as temp:
        path=Path(temp)/'wings.fa'
        with path.open('w') as f:
            for key,t in sorted(wings.items()):print('>'+key,t,sep='\n',file=f)
        cmd=['blastn','-query',path,'-subject',path,'-word_size','9','-evalue','1e-4','-task','blastn',
             '-outfmt','6 qseqid sseqid qstart qend sstart send length nident bitscore']
        hits=[]
        for line in subprocess.check_output(cmd,text=True).splitlines():
            a,bid,*stats=line.split()
            if a[:-1]>=bid[:-1]:continue
            hits.append([a,bid,*stats])
    write(d/'host.tsv.gz','query subject qfirst qlast sfirst slast length matches bits'.split(),hits)
    for t in TAGS:
        align(b,t,queries,d/('extra_'+t+'.tsv.gz'))


def locate(d,out):
    sites=list(read(d/'family_sites.tsv'))
    rows=[]
    for t in TAGS:
        h=qualified(d/('extra_'+t+'.tsv.gz'))
        for r in sites:
            if r['valid']=='1':
                rows.append(check(r['locus_id'],t,h,int(r['second'])-int(r['first'])))
    write(out/'extra.tsv',COLUMNS,rows)


if __name__=='__main__':
    {'live':covered,'score':locate}[sys.argv[1]](*map(Path,sys.argv[2:]))

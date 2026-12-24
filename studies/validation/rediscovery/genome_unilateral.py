"""Exploratory single-carrier ascertainment with a projected companion cut."""
from collections import Counter,defaultdict
from bisect import bisect_left,bisect_right
import gzip
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_discover as d

CONTROLS=['dm6','droSec1','droSim1']
NAMES=['yakuba','erecta']


def nominations(src,side):
    candidates=sorted((a for a in d.collect(src/(side+'.gz'),CONTROLS)
                       if a.size>=100 and a.last-a.cut<=25),key=lambda a:(a.contig,a.start))
    cluster=[]
    far=0
    for a in candidates+[None]:
        if cluster and (not a or a.contig!=cluster[0].contig or a.start>=far):
            if len(cluster)>=2 and len({x.genome for x in cluster})==len(cluster) and all(
                    max(z)-min(z)<=25 for z in ([x.start for x in cluster],[x.end for x in cluster])):
                yield from cluster
            cluster=[]
            far=0
        if a:
            cluster.append(a)
            far=max(far,a.end)


def projections(src,paf):
    items=defaultdict(list)
    index=defaultdict(list)
    for h,side in enumerate(('left','right')):
        for a in nominations(src,side):
            items[h,a.contig].append(a)
            index[h,a.contig].append(a.start)
    hits=defaultdict(list)
    with gzip.open(paf,'rt') as f:
        for line in f:
            c,n,x,y,s,t,m,i,j,_,_,q,*tags=line.rstrip().split('\t')
            if not 35<=int(q)<255 or 'tp:A:P' not in tags:
                continue
            n,x,y,m,i,j=map(int,(n,x,y,m,i,j))
            cigar=next(z[5:] for z in tags if z.startswith('cg:Z:'))
            for h,chrom,target,lo,hi in ((0,c,t,x,y),(1,t,c,i,j)):
                rows=items[h,chrom]
                ix=index[h,chrom]
                relevant=[a for a in rows[bisect_left(ix,lo+500):bisect_right(ix,hi-500)]
                          if a.end+500<=hi]
                if not relevant:
                    continue
                qlo,qhi=(x,y) if s=='+' else (n-y,n-x)
                measure=(d.trace(cigar.translate(str.maketrans('ID','DI')),i,qlo,j,qhi) if h
                         else d.trace(cigar,qlo,i,qhi,j))
                for a in relevant:
                    start,end=(a.start,a.end) if h or s=='+' else (n-a.end,n-a.start)
                    b,e,matches,u,v=measure(start,end)
                    if h and s=='-':
                        b,e=n-e,n-b
                    hits[h,a].append((target,s,b,e,matches,u,v))
    return items,hits


def build(src,base,out):
    out.mkdir()
    items,hits=projections(src,base/'a13/renew/ye.paf.gz')
    print('one-sided control jumps',sum(map(len,items.values())),Counter(map(len,hits.values())),flush=True)
    save(items,hits,base,out)


def save(items,hits,base,out):
    genomes=[dict(d.fasta_records(next((base/'a9/genomes').glob(acc+'*.fa'))))
             for acc in ('GCA_047112585','GCA_047116545')]
    controls={g:dict(d.fasta_records(base/'fly'/(g+'.fa'))) for g in CONTROLS}
    rows=[]
    for (h,chrom),group in items.items():
        for a in group:
            traces=hits[h,a]
            if len(traces)!=1:
                continue
            t,s,b,e,m,u,v=traces[0]
            if not 100<=e-b<=12000:
                continue
            strand='+' if s==a.strand else '-'
            other=d.Gap(a.genome,a.chrom,a.cut,a.last,t,b,e,strand)
            first,second=(other,a) if h else (a,other)
            features=next(d.evidence([(first,second)],{first:[(second.contig,s,second.start,
                                     second.end,m,u,v)]},*genomes,controls))
            rows.append([NAMES[h],*features])
    d.write(out/'features.tsv',['seed',*d.FIELDS],rows)


def score(src,project,out):
    out.mkdir(exist_ok=True)
    known=defaultdict(list)
    for branch in [src,src/'rescue']:
        for r in d.read(branch/'coords.tsv',d.COORDS):
            known[r['sample'],r['contig']].append((int(r['start']),int(r['end'])))
    accepted=[]
    for i,row in enumerate(d.read(project/'features.tsv',['seed',*d.FIELDS]),1):
        r=d.parse(row)
        r['row']=i
        if d.tier(r) in ('STRICT','RESCUE'):
            accepted.append(r)
    calls,coords=[],[]
    for i,group in enumerate(d.components(accepted),1):
        k=f'W{i:06d}'
        choices=[]
        for g in NAMES:
            votes=[r for r in group if r['seed']==g]
            if votes and d.reconcile(votes) in ('STRICT','RESCUE'):
                choices.append(votes)
        best=min(choices or [group],key=lambda rows:(-len(rows),sum(r['near_ed'] for r in rows)))
        r=min(best,key=d.priority)
        overlap=any(x[h+'_start']<b and x[h+'_end']>a for x in group
                    for h,g in zip(('first','second'),NAMES) for a,b in known[g,x[h+'_contig']])
        if overlap:
            state='OVERLAP'
        elif not choices:
            state='INSUFFICIENT'
        elif (len({(x['first_contig'],x['second_contig'],d.orientation(x)) for x in group})!=1 or
              any(max(x[name] for x in group)-min(x[name] for x in group)>25 for name in
                  ['first_start','first_end','second_start','second_end'])):
            state='CONFLICT'
        else:
            state='ONE_SIDED'
            for h,name,strand in [('first','yakuba','+'),('second','erecta',d.orientation(r))]:
                coords.append((k,name,r[h+'_contig'],r[h+'_start'],r[h+'_end'],strand,state,
                               ','.join(sorted(x['control'] for x in best))))
        calls.append((k,r['seed'],r['row'],','.join(str(x['row']) for x in group),state))
    print(Counter(x[-1] for x in calls))
    d.write(out/'coords.tsv',d.COORDS,coords)
    d.write(out/'calls.tsv','locus_id seed representative rows decision'.split(),calls)


def extract(base,out):
    d.extract(out,{g:dict(d.fasta_records(next((base/'a9/genomes').glob(acc+'*.fa'))))
                   for g,acc in zip(NAMES,('GCA_047112585','GCA_047116545'))})

if __name__=='__main__':
    {'build':build,'score':score,'extract':extract}[sys.argv[1]](*map(Path,sys.argv[2:]))

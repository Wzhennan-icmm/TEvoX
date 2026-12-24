"""Conservative review of whole-genome inverted-end hypotheses."""
from collections import defaultdict, Counter
import csv
import gzip
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import sys
from seed_group import write as store,rc
from tevox_ultrashort import fasta
from tevox_nonauto import simple,coding
from tevox_relic import write

METRICS='key species contig start end width host periodic long_orf veto extended reference'.split()
STARS='center edges physical usable anonymous tsd_width witnesses disposition'.split()


def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        yield from csv.DictReader(f,delimiter='\t')


def local(d):
    seqs=dict(fasta(d.parent/'contexts.fa'))
    keys={r['key']:r for r in read(d/'places.tsv.gz')}
    quality=[]
    for k,t in seqs.items():
        if sha256(t.encode()).hexdigest()!=keys[k]['seq_sha']: raise ValueError('context mismatch')
        mid=t[120:-120]
        quality.append([k,int(simple(mid)),int(coding(mid)),
                        sum(1<<(w-2) for w in range(2,11) if t[120-w:120]==t[-120:-120+w])])
    store(d/'quality.tsv.gz','key periodic long_orf mask'.split(),quality)
    # Candidate copies in different clusters may share background as well.
    # Generate a sparse conflict graph from exact 15-mers on either wing.
    signatures=defaultdict(list)
    for k,t in seqs.items():
        words=set()
        for flank in [t[:108],t[-108:]]:
            for i in range(len(flank)-14):
                w=flank[i:i+15]
                if len(set(w))>=3 and all(w.count(b)<11 for b in 'ACGT'):
                    words.add(min(w,rc(w)))
        for word in words:
            signatures[word].append(k)
    # Edges with at least two shared words, or a high-copy wing, are unsafe.
    high=set()
    pairs=Counter()
    for ids in signatures.values():
        if len(ids)>128:
            high.update(ids)
        elif len(ids)>1:
            pairs.update(combinations(ids,2))
    store(d/'wings.tsv.gz',['one','two'],((a,b) for (a,b),n in sorted(pairs.items()) if n>=2))
    store(d/'frequent.tsv.gz',['key'],([k] for k in sorted(high)))
    print('High-copy wings',len(high),'pairs',sum(x>=2 for x in pairs.values()))


def separate(a,b):
    return (a['species']!=b['species'] or a['contig']!=b['contig'] or
            int(b['start'])-int(a['end'])>50000 or int(a['start'])-int(b['end'])>50000)


def score(d,host_file,out):
    out.mkdir(parents=True,exist_ok=True)
    place={r['key']:r for r in read(d/'places.tsv.gz')}
    quality={r['key']:r for r in read(d/'quality.tsv.gz')}
    tx={r['locus_id']:int(r['host']) for r in read(host_file)}
    high={r['key'] for r in read(d/'frequent.tsv.gz')}
    if tx.keys()!=place.keys() or quality.keys()!=place.keys():
        raise ValueError('incomplete host screen or quality panel')
    annotations=defaultdict(list)
    for r in read(d/'library.tsv.gz'): annotations[r['copy']].append(r)
    meta={}
    for k,r in sorted(place.items()):
        labels=annotations[k]
        alerts=dict(host=int(tx[k] or int(r['exon'])),periodic=int(quality[k]['periodic']),
                    long_orf=int(quality[k]['long_orf']),veto=int(any(x['veto']=='1' for x in labels)),
                    extended=int(any(x['extended']=='1' for x in labels)))
        meta[k]=dict(r,**alerts,reference=int(bool(labels)),bad=any(alerts.values()) or k in high)
    store(out/'audit.tsv.gz',METRICS+['frequent'],([*(r[c] for c in METRICS),int(k in high)] for k,r in meta.items()))
    related=defaultdict(set)
    for r in read(d/'wings.tsv.gz'):
        a,b=r['one'],r['two']
        related[a].add(b)
        related[b].add(a)
    hits=defaultdict(dict)
    for r in read(d/'edges.tsv.gz'):
        a,b=r['one'],r['two']
        if a==b or a in hits[b] or not .7<=int(r['matches'])/int(r['length'])<=1:
            raise ValueError('bad pair')
        hits[a][b]=hits[b][a]=int(r['matches'])
    def select(k,candidates):
        # One primary center, strongest matches first. No joining distant endpoints
        # through a chain of weak or incompatible neighbors.
        seen=[k]
        for q in sorted(candidates,key=lambda x:(-hits[k][x],x)):
            if all(q not in related[p] and separate(meta[p],meta[q]) for p in seen):
                seen.append(q)
        return seen
    records=[]
    for k,edges in sorted(hits.items()):
        if len(edges)<2:continue
        phys=select(k,edges)
        safe=[x for x in edges if not meta[x]['bad']]
        valid=[] if meta[k]['bad'] else select(k,safe)
        novel=[] if meta[k]['bad'] or meta[k]['reference'] else select(k,[x for x in safe if not meta[x]['reference']])
        cut,ids='.',[]
        call='FEW_LOCATIONS' if len(phys)<3 else 'MASKED' if len(valid)<3 else 'WIDTH_CONFLICT'
        for name,allowed in [('UNNAMED_STRUCTURE',novel),('REFERENCE_STRUCTURE',valid)]:
            if len(allowed)<3:continue
            for w in range(10,1,-1):
                def tsd(q):
                    return int(quality[q]['mask']) & (1<<(w-2))
                if not tsd(k):continue
                points=select(k,[x for x in safe if tsd(x) and
                              (name=='REFERENCE_STRUCTURE' or not meta[x]['reference'])])
                if len(points)>=3:
                    cut,ids,call=w,points,name
                    break
            if ids: break
        records.append([k,len(edges),len(phys),len(valid),len(novel),cut,','.join(ids) or '.',call])
    write(out/'stars.tsv',STARS,records)
    # Conservatively merge reviews sharing any physical interval. This is a
    # count of independent candidate groups and does not assign a TE family.
    candidates={r[0]:r for r in records if r[-1].endswith('_STRUCTURE')}
    roots={k:k for k in candidates}
    def find(x):
        while x!=roots[x]:
            roots[x]=roots[roots[x]]
            x=roots[x]
        return x
    by=defaultdict(set)
    for k,r in candidates.items():
        for q in r[-2].split(','):
            x=meta[q]
            by[x['species'],x['contig']].add((int(x['start']),int(x['end']),k))
    for loc in by.values():
        end=-1
        for x,y,k in sorted(loc):
            if x<end:
                lo,hi=sorted([find(first),find(k)])
                roots[hi]=lo
            else:
                first=k
            end=max(y,end)
    groups=defaultdict(list)
    for k,r in candidates.items():groups[find(k)].append(r)
    families=[]
    for key,items in sorted(groups.items()):
        best=min(items,key=lambda r:(r[-1]!='UNNAMED_STRUCTURE',-len(r[-2].split(',')),-int(r[5]),r[0]))
        members=best[-2].split(',')
        families.append([key,best[0],len(items),len(members),len({meta[x]['species'] for x in members}),
                         best[5],best[6],best[7]])
    write(out/'groups.tsv','group center nominations witnesses species width members status'.split(),families)
    stats=Counter(row[-1] for row in records)
    blocks=Counter(row[-1] for row in families)
    print('Genome-first',stats,blocks)
    write(out/'stats.tsv',['filter','count'],
          [(k,sum(r[k] for r in meta.values())) for k in METRICS[6:]]+
          [('high_copy',len(high)),('permitted',sum(not r['bad'] for r in meta.values())),
           ('anonymous',sum(not r['bad'] and not r['reference'] for r in meta.values()))]+
          sorted(stats.items())+[('group_'+k,n) for k,n in sorted(blocks.items())])


if __name__=='__main__':
    {'local':local,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

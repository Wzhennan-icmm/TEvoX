"""Reduce shared short-sequence nominations to provisional independent host blocks."""
from collections import defaultdict,Counter
from pathlib import Path
import sys,csv,gzip
from bisect import bisect_left
from itertools import accumulate
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_mosaic import align
from tevox_locate import fasta_records

LOCI='G002961 G003120 G005603 G006043 G003165 G006058 G002427 G001210 G001816 G004922 R000903 R001138 R001218 R001280 R001713'.split()
TARGETS = 'dm6 droSim1 droSec1 droAna2'.split()
FIELDS='locus_id sample block family role aligned'.split()
META='locus_id sample assembly contig start end strand label flank_left flank_right'.split()


def opened(path,mode):
    return gzip.open(path,mode+'t') if path.suffix=='.gz' else path.open(mode,newline='')


def write(path,fields,rows):
    with opened(path,'w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)


def table(path):
    with opened(path,'r') as f:
        yield from csv.DictReader(f,delimiter='\t')


def reverse(a):
    return a.translate(str.maketrans('ACGT','TGCA'))[::-1]


def masks(path):
    beds=defaultdict(list)
    for line in path.read_text().splitlines():
        c,x,y,_,_,_,_,_=line.split()
        beds[c].append((int(x),int(y)))
    for c,intervals in beds.items():
        intervals.sort()
        beds[c]=([a for a,b in intervals],list(accumulate((b for a,b in intervals),max)),intervals)
    return dict(beds)


def outside(bed,c,a,b):
    # Protect TE-internal similar sequence from the flank comparison.
    if c not in bed:
        return a,b
    starts,ends,rows=bed[c]
    i=bisect_left(starts,b)-1
    x,y=a,b
    while i>=0 and ends[i]>a:
        if rows[i][1]>a:
            x,y=min(x,rows[i][0]),max(y,rows[i][1])
        i-=1
    return x,y


def contexts(seq,x,y,z):
    l,r=seq[max(0,x-252):max(0,x-12)].decode(),seq[y+12:y+252].decode()
    return (l,r) if z=='+' else (reverse(r),reverse(l))


def extract(base):
    source=base/'a18/dispersal'
    positions=defaultdict(dict)
    for r in table(source/'contexts.tsv.gz'):
        if r['eligible']=='1':
            positions[r['assembly']][r['locus_id'],r['contig'],int(r['start']),int(r['end'])]=r['label']
    for t in TARGETS:
        hits=defaultdict(list)
        for r in table(source/(t+'.tsv.gz')):
            k,c,a,b=r['locus_id'],r['contig'],int(r['start']),int(r['end'])
            key=k,c,a,b
            if key in positions[t]:
                hits[c].append((k,a,b,r['strand'],positions[t].pop(key)))
        if positions[t]:
            raise ValueError('unmatched genome candidates')
        bed=masks(base/'fly'/(t+'.bed'))
        for c,seq in fasta_records(base/'fly'/(t+'.fa')):
            for k,a,b,z,label in hits.pop(c,[]):
                x,y=outside(bed,c,a,b)
                left,right=contexts(seq,x,y,z)
                body=seq[a:b].decode()
                yield k,t,c,a,b,z,label,left,right,body if z=='+' else reverse(body)
        if hits:
            raise ValueError('missing contig')


def project(pivot,seq):
    cells,_=align(pivot,seq)
    return ''.join('-' if i is None else seq[i] for i in cells)


def words(seq):
    return {x for i in range(len(seq)-14) for x in [seq[i:i+15]]
            if set(x)<=set('ACGT') and len(set(x))>=3 and max(map(x.count,'ACGT'))<10}


def evidence(candidates,folder):
    meta,edges,seqs=[],[],{}
    left,right=defaultdict(set),defaultdict(set)
    prev={}
    current=None
    for i,(k,t,c,a,b,z,f,l,r,body) in enumerate(sorted(candidates)):
        if current!=k:
            left.clear()
            right.clear()
            current=k
        u=f'C{i:05d}'
        if (k,t,c) in prev:
            last,end=prev[k,t,c]
            if a-end<50000:
                edges.append((last,u,'near'))
        prev[k,t,c]=u,b
        lw,rw=words(l),words(r)
        def visit(index,tokens):
            hits=set()
            for token in tokens:
                hits.update(index[token])
                index[token].add(u)
            return hits
        both=visit(left,lw)&visit(right,rw)
        edges.extend((v,u,'both') for v in sorted(both))
        meta.append([k,u,t,c,a,b,z,f,len(lw),len(rw)])
        seqs[u]=body
    write(folder/'candidates.tsv.gz',META,meta)
    write(folder/'edges.tsv.gz',['first','second','reason'],edges)
    return seqs


def score(folder,out):
    meta={r['sample']:r for r in table(folder/'candidates.tsv.gz')}
    leader={u:u for u in meta}
    def find(u):
        while u!=leader[u]:
            leader[u]=leader[leader[u]]
            u=leader[u]
        return u
    for e in table(folder/'edges.tsv.gz'):
        a,b=find(e['first']),find(e['second'])
        if e['reason'] not in ('near','both') or meta[a]['locus_id']!=meta[b]['locus_id']:
            raise ValueError('bad edge')
        leader[max(a,b)]=min(a,b)
    groups=defaultdict(list)
    for u in meta:
        groups[find(u)].append(u)
    counts=defaultdict(Counter)
    assignment=[]
    for g,keys in sorted(groups.items()):
        k=meta[g]['locus_id']
        labels={meta[u]['label'] for u in keys}
        if 'VETO' in labels:
            family='VETO'
        elif len(labels)==1 and 'PARTIAL' not in labels:
            family=next(iter(labels))
        else:
            family='.'
        risk=any(min(int(meta[u]['flank_left']),int(meta[u]['flank_right']))<25 for u in keys)
        if risk and family!='VETO':
            family='.'
        cnt=counts[k,family]
        cnt['n']+=len(keys)
        cnt['blocks']+=1
        cnt['risk']+=risk
        cnt['multi']+=len({meta[u]['assembly'] for u in keys})>1
        assignment.extend([k,u,'B'+g[1:],family] for u in keys)
    write(out/'blocks.tsv.gz',FIELDS[:4],assignment)
    write(out/'independence.tsv','locus_id family n blocks multi_assembly weak_flank'.split(),
          ([k,f,c['n'],c['blocks'],c['multi'],c['risk']] for (k,f),c in sorted(counts.items())))
    return assignment


def run(base,dest):
    queries=defaultdict(dict)
    for path in ('a16/trim/alleles.tsv','a17/genome/alleles.tsv'):
        for row in table(base/path):
            if row['locus_id'] in LOCI:
                queries[row['locus_id']][row['sample']]=row['body']
    bundle=dest/'bundle'
    bundle.mkdir(parents=True,exist_ok=True)
    seqs=evidence(list(extract(base)),bundle)
    assignment=score(bundle,bundle)
    rows=[]
    for k in sorted(queries):
        seq=max(queries[k].values(),key=lambda x:(len(x),x))
        for sample,q in sorted(queries[k].items()):
            rows.append([k,sample,sample,'.','query',project(seq,q)])
        for j,u,g,f in assignment:
            if k==j:
                rows.append([k,u,g,f,'copy',project(seq,seqs[u])])
    write(dest/'panel.tsv.gz',FIELDS,rows)


if __name__=='__main__':
    {'live':run,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

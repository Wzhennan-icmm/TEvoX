"""Find structural repeat candidates independently of insertion nominations."""
import csv
from collections import Counter,defaultdict
import gzip
from pathlib import Path
import sys
from hashlib import sha256

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records

SPECIES = {'yakuba':'GCF_016746365.2','erecta':'GCF_003286155.1'}
META='key species contig start end width exon seq_sha'.split()
LINKS='one two matches length orientation'.split()


def rc(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def write(path,head,rows):
    with gzip.open(path,'wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


def fetch(b,d):
    for sp,name in SPECIES.items():
        masks=defaultdict(set)
        with gzip.open(next(b.glob(name+'*gff.gz')),'rt') as f:
            for line in f:
                if line.startswith('#'): continue
                c,_,kind,a,e,*_=line.split('\t')
                if kind in ('exon','CDS','pseudogene'):
                    a,e=int(a)-1,int(e)
                    for k in range(a//10000,e//10000+1):
                        masks[c,k].add((a,e))
        coords=defaultdict(list)
        with gzip.open(d/(sp+'.tsv.gz'),'rt') as f:
            for line in f:
                c,x,y,w=line.split()
                coords[c].append(tuple(map(int,(x,y,w))))
        for c,seq in fasta_records(next(b.glob(name+'*.fa'))):
            for x,y,w in coords.pop(c,[]):
                if x<120 or y+120>len(seq): continue
                overlap=any(a<y and x<e for k in range(x//10000,y//10000+1) for a,e in masks[c,k])
                dna=seq[x-120:y+120].decode()
                if set(dna)-set('ACGT'):continue
                assert dna[120:130]==rc(dna[-130:-120]) and dna[120-w:120]==dna[-120:-120+w]
                yield sp,c,x,y,w,int(overlap),dna
        if coords: raise ValueError('missing contig')


def cluster(b,d):
    # Cheap orientation-independent interior seeds, then verify full bodies.
    hits,detail,seqs=defaultdict(set),{},{}
    for i,(*meta,seq) in enumerate(fetch(b,d)):
        k='S%06d'%i
        t=seq[120:-120]
        detail[k]=[k,*meta,sha256(seq.encode()).hexdigest()]
        seqs[k]=seq
        # Reverse complement has the same inverted terminal word.
        for q in (t,rc(t)):
            for j in [len(q)//3,len(q)//2,len(q)*2//3]:
                hits[len(q),q[:10],j,q[j-4:j+5]].add(k)
    nominated={tuple(sorted(v)) for v in hits.values() if len(v)>=3}
    del hits
    # Do not compare all pairs in a large satellite array.
    over=set().union(*(v for v in nominated if len(v)>256))
    seen=set()
    pairs=[]
    for group in sorted(nominated):
        if len(group)>256:continue
        for i,k in enumerate(group):
            if k in over: continue
            a=seqs[k][120:-120]
            for l in group[i+1:]:
                if l in over or (k,l) in seen:continue
                seen.add((k,l))
                q=seqs[l][120:-120]
                plus,minus=[sum(c==u for c,u in zip(a,t)) for t in (q,rc(q))]
                m=max(plus,minus)
                if 10*m>=7*len(a) and plus!=minus:
                    pairs.append((k,l,m,len(a),'+' if plus>minus else '-'))
    count=Counter(x for k,l,*_ in pairs for x in (k,l))
    selected={k for k,n in count.items() if n>=2}
    edges=[r for r in pairs if set(r[:2]) & selected]
    ids=sorted({x for r in edges for x in r[:2]})
    write(d/'places.tsv.gz',META,(detail[k] for k in ids))
    write(d/'edges.tsv.gz',LINKS,edges)
    with (d.parent/'contexts.fa').open('w') as f:
        for k in ids: print('>'+k,seqs[k],sep='\n',file=f)
    print(len(detail),'valid windows',len(over),'saturated',len(ids),'family-compatible placements',len(edges),'edges')
    (d/'index.tsv').write_text('windows\tsaturated\tplacements\tedges\n%d\t%d\t%d\t%d\n'%
                               (len(detail),len(over),len(ids),len(edges)))


if __name__=='__main__':
    cluster(*map(Path,sys.argv[1:]))

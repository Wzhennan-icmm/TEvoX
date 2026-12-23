"""Compute sequence and annotation QC after the coordinate-only nomination stage."""
from collections import defaultdict,Counter
from pathlib import Path
import math
import csv
import sys
from indels_pairs import read,table,gaps
HERE=Path(__file__).resolve()
sys.path.insert(0,str(HERE.parents[3]/'scripts'))
sys.path.insert(0,str(HERE.parents[1]/'independent'))
from tevox_orthology import sequences, IntervalIndex, TE
from families import exclusion_key

RC=bytes.maketrans(b'ACGTN',b'TGCAN')


def interval(species,path):
    records=defaultdict(list)
    with path.open() as f:
        for chrom,a,b,i,_,strand,name,_ in csv.reader(f,delimiter='\t'):
            records[chrom].append(TE(species,chrom,int(a),int(b),i,strand,name))
    return {c:IntervalIndex(v) for c,v in records.items()}


def entropy(seq):
    seq=bytes(seq)
    count=Counter(seq[i:i+3] for i in range(len(seq)-2))
    return -sum(n/(len(seq)-2)*math.log2(n/(len(seq)-2)) for n in count.values())


def classify(chrom,a,b,seq,idx):
    hits=idx[chrom].query(a if a<b else a-1,b if a<b else b+1) if chrom in idx else []
    labels=sorted({h.family for h in hits})
    test=[seq[a-100:a],seq[b:b+100]]
    if a+45<=b:
        test.append(seq[a:b])
    if any(exclusion_key(n) in ('DNAREP1_DM','TART_DV') for n in labels):
        verdict='VETO_BED'
    elif a<500 or b+500>len(seq) or set(seq[a-500:b+500])-set(b'ACGT'):
        verdict='UNCERTAIN'
    elif min(map(entropy,test))<3.7:
        verdict='LOW_COMPLEXITY'
    else:
        verdict='PASS'
    return verdict,','.join(labels) or '.'


def run(d,fly,merged):
    folder=d/'bundle'
    rows=defaultdict(list)
    for r in read(folder/'candidates.tsv'):
        if r['status'] in {'SINGLE','MULTIPLE'}:
            rows[r['locus_id']].append(r)
    ai={g.row:g for g in gaps(folder/'gaps.tsv')}
    records=[]
    queries={}
    for g in ('dm6','droSim1','droSec1','droYak2','droEre1'):
        db=sequences(fly/(g+'.fa'))
        idx=interval(g,merged/(g+'.bed'))
        for k,rs in rows.items():
            if g in ('droYak2','droEre1'):
                key='y_row' if g=='droYak2' else 'e_row'
                intervals=[(ai[int(r[key])].contig,ai[int(r[key])].a,ai[int(r[key])].b) for r in rs]
                top=next(r for r in rs if r['chosen']=='1')
                p=ai[int(top[key])]
                seq=bytes(db[p.contig][p.a:p.b])
                name=k+('.yakuba' if g=='droYak2' else '.erecta')
                queries[name]=seq if g=='droYak2' or top['sense']=='+' else seq.translate(RC)[::-1]
            else:
                intervals=[(r['chrom'],int(r['left']),int(r['right'])) for r in rs if r['control']==g]
            for c,a,b in intervals:
                records.append((k,g,c,a,b,*classify(c,a,b,db[c],idx)))
        del db,idx
    table(folder/'sequence.tsv','locus_id genome_id contig start end qc labels',records)
    rejects={r[0] for r in records if r[5]!='PASS'}
    with (d/'input.fa').open('xb') as f:
        for name,seq in queries.items():
            if name.split('.')[0] not in rejects:
                f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
    print('input loci',len(rows)-len(rejects),Counter(r[5] for r in records))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

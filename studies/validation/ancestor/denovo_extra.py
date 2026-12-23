"""Pair unlabelled repeat islands without a synteny or occupancy requirement."""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_denovo as dn


def records(assembly, source):
    dna=dn.fasta(root/(assembly+'.fa'))
    with source.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            c,a,b=r['contig'],int(r['start']),int(r['end'])
            if not 100<=b-a<=500 or dn.overlaps(mask,assembly,c,a,b):
                continue
            raw=dn.region(dna,c,a,b)
            if set(raw)-set('ACGT'):
                continue
            rev=dn.rc(raw)
            words={min(raw[i:i+15],rev[b-a-i-15:b-a-i]) for i in range(len(raw)-14)}
            if len(words)>=40:
                yield (c,a,b,raw),words


root, data, mask_path, out=map(Path,sys.argv[1:])
mask=dn.masks(mask_path)
out.mkdir()
left=[]
postings=defaultdict(list)
for item,words in records('droYak2',data/'droYak2.tsv'):
    i=len(left)
    left.append((item,len(words)))
    for w in words:
        postings[w].append(i)

choices=[]
for r,words in records('droEre1',data/'droEre1.tsv'):
    votes=Counter(i for w in words for i in postings.get(w,()))
    for i,n in votes.items():
        y,ny=left[i]
        scale=max(ny,len(words))
        if n>=40 and 2*n>=scale:
            choices.append((-n/scale,-n,y,r))
del postings
seen=set()
n=0
with (out/'pairs.tsv').open('x') as pairs,(out/'positions.tsv').open('x') as coords, \
     (out/'bodies.fa').open('x') as fa,(out/'shared.tsv').open('x') as shared:
    print('locus_id','left_id','right_id',sep='\t',file=pairs)
    print(*dn.POSITIONS,sep='\t',file=coords)
    print('locus_id','shared_fraction','words',sep='\t',file=shared)
    for ratio,minus_count,y,e in sorted(choices):
        if y in seen or e in seen:
            continue
        seen.update([y,e])
        n+=1
        lid=f'X{n:05d}'
        print(lid,lid+'.droYak2',lid+'.droEre1',sep='\t',file=pairs)
        print(lid,round(-ratio,6),-minus_count,sep='\t',file=shared)
        for g,(c,a,b,raw) in zip(['droYak2','droEre1'],[y,e]):
            print(lid,g,c,a,b,'+',sep='\t',file=coords)
            print('>'+lid+'.'+g,raw,sep='\n',file=fa)
        if n==96:break
print('eligible pairings',len(choices),'selected',n)

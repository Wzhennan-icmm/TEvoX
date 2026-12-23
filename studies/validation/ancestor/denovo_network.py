"""Nominate paired probes enriched for recurrence, independent of gap calls and TE labels."""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_denovo as dn


def words(raw):
    n=len(raw)
    rev=dn.rc(raw)
    return {min(raw[i:i+15],rev[n-i-15:n-i]) for i in range(n-14)}


def probe_set(assembly):
    dna=dn.fasta(root/(assembly+'.fa'))
    items,counts,near=[],[],defaultdict(list)
    records=defaultdict(list)
    with (data/(assembly+'.tsv')).open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            c,a,b=r['contig'],int(r['start']),int(r['end'])
            if not 80<=b-a<=1500 or dn.overlaps(mask,assembly,c,a,b):
                continue
            raw=dn.region(dna,c,a,b)
            if set(raw)-set('ACGT'):
                continue
            w=words(raw)
            if len(w)<40: continue
            i=len(items)
            items.append((c,a,b,raw))
            counts.append(len(w))
            for k in w:
                records[k].append(i)
    print(assembly,'masked island probes',len(items),flush=True)
    for i,(c,a,b,raw) in enumerate(items):
        hits=Counter(j for w in words(raw) for j in records[w] if j>i)
        for j,n in hits.items():
            if n>=18 and 5*n>=max(counts[i],counts[j]) and not dn.proximity(c,a,b,*items[j][:3],50000):
                near[i].append((n,j))
                near[j].append((n,i))
    del records
    print(assembly,'recurrent island probes',sum(len(v)>=2 for v in near.values()),flush=True)
    selected=[]
    for i,neighbors in near.items():
        if len(neighbors)<2:
            continue
        chosen=[]
        for j in [i]+[j for n,j in sorted(neighbors,reverse=True)]:
            c,a,b,raw=items[j]
            flank=dn.context(dna[c],a,b)
            if flank and all(not dn.proximity(c,a,b,*items[prev][:3],50000) and
                             not dn.shared(flank,ctx) for prev,ctx in chosen):
                chosen.append((j,flank))
            if not chosen:
                break
        if len(chosen)>=3:
            selected.append((items[i],len(chosen)-1,words(items[i][-1])))
    print(assembly,'context-screened probes',len(selected),flush=True)
    return selected


root,data,mask_path,out=map(Path,sys.argv[1:])
out.mkdir()
mask=dn.masks(mask_path)
left=probe_set('droYak2')
right=probe_set('droEre1')
choices=[]
index=defaultdict(list)
for i,(_,_,w) in enumerate(left):
    for key in w: index[key].append(i)
for e,count,v in right:
    votes=Counter(i for key in v for i in index.get(key,()))
    for i,n in votes.items():
        y,t,w=left[i]
        size=max(len(v),len(w))
        if n>=18 and 5*n>=size:
            choices.append((-min(count,t),-n/size,y,e,n,t,count))
seen=set()
n=0
with (out/'pairs.tsv').open('x') as pairs,(out/'positions.tsv').open('x') as coords, \
     (out/'bodies.fa').open('x') as fa,(out/'shared.tsv').open('x') as shared:
    print('locus_id','left_id','right_id',sep='\t',file=pairs)
    print(*dn.POSITIONS,sep='\t',file=coords)
    print('locus_id','shared_fraction','words','copies_y','copies_e',sep='\t',file=shared)
    for _,ratio,y,e,size,t,count in sorted(choices):
        if y in seen or e in seen: continue
        seen.update([y,e])
        n+=1
        lid=f'N{n:05d}'
        print(lid,lid+'.droYak2',lid+'.droEre1',sep='\t',file=pairs)
        print(lid,round(-ratio,6),size,t,count,sep='\t',file=shared)
        for g,(c,a,b,raw) in zip(['droYak2','droEre1'],[y,e]):
            print(lid,g,c,a,b,'+',sep='\t',file=coords)
            print('>'+lid+'.'+g,raw,sep='\n',file=fa)
        if n==96:break
print('eligible pairings',len(choices),'selected',n)

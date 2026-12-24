"""Independent reference collapse simulation. IDs are randomized before BLAST."""
from collections import Counter
from pathlib import Path
import random
import sys
import csv

BASES='ACGT'


def write(path,fields,rows):
    with path.open('w',newline='') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(fields.split())
        out.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def generate(out):
    out.mkdir()
    rng=random.Random(170424)
    rc=lambda x:x.translate(str.maketrans('ACGT','TGCA'))[::-1]
    dna=lambda n:''.join(rng.choices(BASES,k=n))

    def mutate(x,percent):
        changes=set(rng.sample(range(len(x)),round(len(x)*percent/100)))
        return ''.join(rng.choice(BASES.replace(c,'')) if i in changes else c for i,c in enumerate(x))

    truth=[]
    seq={}
    block=set()
    def emit(x,y,mode,rate=0,idx=0,third=None,conflict=False):
        a='A.'+str(rng.getrandbits(56))+'#LTR/Gypsy'
        b='B.'+str(rng.getrandbits(56))+('#DNA/P' if conflict else '#LTR/Gypsy')
        c='C.'+str(rng.getrandbits(56))+'#LTR/Gypsy' if third else '.'
        if mode=='veto':
            if idx%2:
                a='A.TART_DV.'+str(idx)+'#LTR/Gypsy'
            else:
                block.add(a)
        seq[a]=x
        strand='-' if idx%2 else '+'
        seq[b]=rc(y) if strand=='-' else y
        if third:
            seq[c]=third
        truth.append((a,b,c,mode,len(x),rate,strand))

    for n in (120,240,480,960):
        for rate in (4,12,18):
            for j in range(16):
                parent=dna(n)
                child=mutate(parent,rate)
                if j%4==0:
                    child=child[:n//2]+child[n//2+round(n*.03):]
                emit(parent,child,'positive',rate,j)
    for j in range(24):
        common=dna(280)
        emit(dna(100)+common+dna(120),dna(140)+common+dna(80),'domain',idx=j)
        x=dna(500)
        emit(x,mutate(x,3),'conflict',idx=j,conflict=True)
        y=dna(640)
        emit(y[90:340],y,'contained',idx=j)
        z=dna(960)
        emit(mutate(z,15),z,'chain',idx=j,third=mutate(z,15))
        x=dna(600)
        emit(x,mutate(x,5),'veto',idx=j,third=rc(x[80:300]))
    with (out/'library.fa').open('w') as f:
        for k in sorted(seq):
            print('>'+k,seq[k],sep='\n',file=f)
    (out/'exclude.txt').write_text(''.join(k+'\n' for k in sorted(block)))
    write(out/'truth.tsv','a b c mode length percent strand',truth)


def score(truth,folder,out):
    items=read(truth)
    rows=read(folder/'members.tsv')
    index={r['reference']:r for r in rows}
    if len(index)!=len(rows) or set(index)!={r[k] for r in items for k in 'abc' if r[k]!='.'}:
        raise ValueError('invalid simulation reference set')
    metrics=Counter()
    labels=set()
    for i,t in enumerate(items):
        a,b,c=(index.get(t[k]) for k in 'abc')
        mode=t['mode']
        for member in (a,b,c):
            if member is not None:
                labels.add((member['family'],i))
        same=a['family']==b['family']
        opposite=a['strand']!=b['strand']
        result=(1,int(same),int(same and opposite!=(t['strand']=='-')),
                int(c is not None and a['family']==c['family']),
                int(mode=='veto' and any(x['excluded']=='0' for x in (a,b,c))),
                int(mode!='veto' and any(x and x['excluded']=='1' for x in (a,b,c))))
        keys=[(mode,'all','all')]
        if mode=='positive':
            keys.append((mode,t['length'],t['percent']))
            keys.append((mode,'all',t['percent']))
        for key in keys:
            for j,z in enumerate(result):
                metrics[key,j]+=z
    if len(labels)!=len({f for f,i in labels}):
        raise ValueError('unrelated families merged in simulation')
    write(out/'family-performance.tsv','mode length percent groups same_AB wrong_strand same_AC veto_escape extra_veto',
          ((*key,*(metrics[key,j] for j in range(6))) for key in sorted({key for key,j in metrics})))


if __name__=='__main__':
    {'generate':generate,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

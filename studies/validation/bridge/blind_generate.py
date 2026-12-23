"""Synthetic second-leg challenge. Generate inputs before running predictions."""
import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path
from random import Random

SEEDS = {'A':1528043, 'B':946351, 'C':3082141}
BINS = ((10,19), (20,39), (40,79), (80,180))
VALID = ('normal','near_indel','partial_copy','asymmetric')
NEGATIVE = ('duplicate','opposed','broken','one_side','gap','other','window','window_long')
SLOTS = ('absent','one','two','two','three','three','shifted','unrelated')
COUNT = dict(absent=0,one=1,two=2,three=3,shifted=3,unrelated=3)
W = 1200
ALT = {b:'ACGT'.replace(b,'') for b in 'ACGT'}
RC = str.maketrans('ACGT','TGCA')


def design(rng,panel):
    """Balance every strand × state × length × rate cell for validity."""
    rows = []
    reps = 1 if panel=='A' else 4
    for rate in ((14,20,26,32) if panel=='C' else (12,18,24,30)):
        for cases in (VALID,NEGATIVE):
            n = 16*reps
            slots = list(SLOTS)*(n//len(SLOTS))
            conditions = list(cases)*(n//len(cases))
            rng.shuffle(slots)
            rng.shuffle(conditions)
            for bounds,strand,state,_ in product(BINS,'+-','FJ',range(reps)):
                rows.append((rate,bounds,strand,state,conditions.pop(),slots.pop()))
    rng.shuffle(rows)
    return rows


def branches(p,shared):
    """Substitutions along two branches give net rate p under equal alternatives."""
    stem = p*shared
    return stem,(p-stem)/(1-4*stem/3)


def forward(rng,seq,p,conserve=False):
    return ''.join(rng.choice(ALT[b]) if rng.random() <
                   p*(.35 if conserve and (170<=i<275 or 610<=i<770) else 1.) else b
                   for i,b in enumerate(seq))


def flank(rng,seq,p,gap):
    result = []
    for i,b in enumerate(forward(rng,seq,p,True)):
        if i>12 and rng.random()<gap:
            if rng.random()<.5:
                continue
            result.append(rng.choice('ACGT'))
        result.append(b)
    return ''.join(result)[:W]


def write(file,header,rows):
    with file.open('x') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def generate(root,panel):
    rng = Random(SEEDS[panel])
    root.mkdir(parents=True)
    templates,bridges,truth,profiles = [],[],[],[]
    direct,middle,targets = [],[],[]
    for idx,(rate,bounds,strand,state,case,slot) in enumerate(design(rng,panel)):
        key = f'L{idx:05d}'
        length = rng.randint(*bounds)
        gc = rng.uniform(.25,.66) if panel=='C' else rng.uniform(.32,.58)

        def bases(n):
            return ''.join(rng.choices('ACGT',(1-gc,gc,gc,1-gc),k=n))

        def put(left,inner,right):
            name = f't{rng.getrandbits(63):016x}'
            prefix = bases(rng.randint(80,480))+left
            suffix = right+bases(rng.randint(80,480))
            dna = prefix+inner+suffix
            start = len(prefix)
            if strand=='-':
                start = len(suffix)
                dna = dna.translate(RC)[::-1]
            targets.append((name,dna))
            return name,start,start+len(inner)

        l,r,b = bases(W+60),bases(W+60),bases(length)
        original = list('ABCD')
        rng.shuffle(original)
        for g,form in zip(original,'FFJJ'):
            p = rng.uniform(.021,.065)
            body = forward(rng,b,p) if form=='F' else ''
            dna = flank(rng,l,p,.003)[::-1]+body+flank(rng,r,p,.003)
            direct.append((key+'.'+g,dna))
            templates.append((key,g,key+'_'+g,W,W+len(body),'+','.'))
        stem,q = branches(rate/100,.4 if panel=='C' else .6)
        x,y,z = forward(rng,l,stem,True),forward(rng,r,stem,True),forward(rng,b,stem)
        n = COUNT[slot]
        forms = []
        for j,g in enumerate(rng.sample('MNP',n)):
            form = rng.choice('FJ')
            forms.append(form)
            p = rng.uniform(.04,.08)
            body = forward(rng,z,p) if form=='F' else ''
            dna = flank(rng,x,p,.004)[::-1]+body+flank(rng,y,p,.004)
            if slot=='shifted' and not j:
                delta = rng.randint(12,32)
                dna = rng.choice((dna[delta:]+bases(delta),bases(delta)+dna[:-delta]))
            if slot=='unrelated' and not j:
                dna = bases(len(dna))
            middle.append((key+'.'+g,dna))
            bridges.append((key,g,key+'_'+g,W,W+len(body),'+',form,'A,B,C,D',1,'.'))

        left = flank(rng,x,q,.006)[::-1]
        right = flank(rng,y,q,.006)
        full = forward(rng,z,q)
        body = full if state=='F' else ''
        if case in ('near_indel','asymmetric'):
            i,k = ((rng.randint(3,11),rng.randint(1,4)) if case=='near_indel'
                   else (rng.randint(300,580),rng.randint(32,160)))
            if rng.random()<.5:
                left = left[:-i]+bases(k)+left[-i:]
            else:
                right = right[:i]+bases(k)+right[i:]
        if case in ('partial_copy','window','window_long'):
            bounds_copy = ((160,340) if case!='window_long'
                           else (360,890) if panel=='C' else (330,580))
            ll,rr = rng.randint(*bounds_copy),rng.randint(*bounds_copy)
            put(bases(W-ll)+left[-ll:],body,right[:rr]+bases(W-rr))
        if case in ('duplicate','opposed'):
            other = body if case=='duplicate' else (full if state=='J' else '')
            put(left,other,right)
        if case=='broken':
            put(left,'','')
            put('','',right)
        elif case=='one_side':
            if rng.random()<.5:
                put(left,body,bases(W))
            else:
                put(bases(W),body,right)
        elif case=='gap':
            put(left[:-50],'N'*rng.randint(160,420),right[50:])
        elif case=='other':
            put(left,bases(length+rng.randint(50,180)),right)
        elif case not in ('window','window_long'):
            placement = put(left,body,right)
        ok = case in VALID
        truth.append((key,case,rate,f'{bounds[0]}-{bounds[1]}',length,strand,state,int(ok),
                      *(placement if ok else ('.',-1,-1))))
        profiles.append((key,slot,n,sum(f==state for f in forms),int(rate>=24)))

    for name,records in [('genome',targets),('direct',direct),('bridge',middle)]:
        rng.shuffle(records)
        assert len({k for k,_ in records})==len(records)
        with (root/(name+'.fa')).open('x') as f:
            for k,dna in records:
                f.write(f'>{k}\n{dna}\n')
    write(root/'templates.tsv','locus_id genome_id contig start end strand mask',templates)
    write(root/'bridges.tsv','locus_id genome_id contig start end strand state sources strong mask',bridges)
    write(root/'groups.tsv','genome_id group_id',[(g,g) for g in 'MNP'])
    write(root/'truth.tsv','locus_id case rate bin length strand state valid contig start end',truth)
    write(root/'profiles.tsv','locus_id availability bridges matching distant',profiles)
    inputs = sorted(root.iterdir())
    with (root/'inputs.sha256').open('x') as f:
        for p in inputs:
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('panel',choices=SEEDS)
    args = parser.parse_args()
    generate(args.root,args.panel)

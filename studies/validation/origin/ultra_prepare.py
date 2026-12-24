"""Prepare the 23 + 270 existing alleles and the simulated panel."""
import csv
from pathlib import Path
import random
import shutil
import sys


def real(short, long, saudit, laudit, out):
    out.mkdir(parents=True)
    for a,b,name in [(short/'alleles.tsv',long/'alleles.tsv','alleles.tsv'),
                     (saudit/'summary.tsv',laudit/'summary.tsv','summary.tsv'),
                     (saudit/'queries.tsv',laudit/'queries.tsv','queries.tsv')]:
        with (out/name).open('w') as f:
            seen=set()
            for path,group,total in [(a,'S',23),(b,'U',270)]:
                items=set()
                with path.open() as g:
                    r=csv.DictReader(g,delimiter='\t')
                    if group=='S':
                        w=csv.DictWriter(f,r.fieldnames,delimiter='\t',lineterminator='\n')
                        w.writeheader()
                    for row in r:
                        k=row['locus_id']
                        if not k.startswith(group) or k=='U000885':
                            continue
                        if 'query' in row:
                            row['query']=group+row['query']
                        items.add(k)
                        w.writerow(row)
                assert len(items)==total
                seen.update(items)
            assert len(seen)==293


def simulate(lib, out):
    out.mkdir(parents=True)
    rng=random.Random(517233142)

    def dna(n):
        return ''.join(rng.choices('ACGT',k=n))

    def mutate(seq,p):
        return ''.join(rng.choice('ACGT'.replace(b,'')) if rng.random()<p else b for b in seq)

    def rc(seq):
        return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]

    shutil.copyfile(lib/'library.fa',out/'library.fa')
    shutil.copyfile(lib/'exclude.txt',out/'exclude.txt')
    (out/'controls.fa').write_text('>unlinked_control\n'+dna(512)+'\n')
    cases=[('family',n,p) for n in (20,24,30,40) for p in (0,10,20)]
    cases.extend((s,30,0) for s in ['background','excluded','duplicate','competition','simple'])
    with (out/'alleles.tsv').open('w') as a,(out/'library.fa').open('a') as libout, \
            (out/'exclude.txt').open('a') as veto,(out/'truth.tsv').open('w') as t:
        print('locus_id\tsample\tgroup\tleft\tbody\tright',file=a)
        print('locus_id\tkind\tlength\trate\ttarget\tstrand',file=t)
        print(file=libout)
        ids=list(range(12*len(cases)))
        rng.shuffle(ids)
        for kind,n,p in cases:
            for i in range(12):
                index=ids.pop()
                key=f'L{index:04d}'
                target=f'R{index:04d}#DNA/sim'
                z='-' if i%2 else '+'
                region='ATG'*10 if kind=='simple' else dna(n)
                if kind!='background':
                    print('>'+target,dna(64)+region+dna(64),sep='\n',file=libout)
                if kind=='competition':
                    print('>rival'+key,dna(64)+region+dna(64),sep='\n',file=libout)
                if kind=='excluded':
                    print(target,file=veto)
                print(key,kind,n,p,target if kind=='family' else '.',z,sep='\t',file=t)
                ancestor=mutate(region if z=='+' else rc(region),p/100)
                left,right=dna(120),dna(120)
                for j in range(4):
                    body=mutate(ancestor,.1) if kind in ('family','background') else ancestor
                    group=f'G{j}' if kind!='duplicate' else 'G0'
                    print(key,kind+str(j),group,left,body,right,sep='\t',file=a)


if __name__=='__main__':
    a,b,c,d,out=map(Path,sys.argv[1:])
    real(a,b,c,d,out/'raw')
    simulate(b,out/'simraw')

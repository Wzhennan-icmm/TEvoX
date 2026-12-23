"""Create labelled assemblies separately from all alignment and scoring commands."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from hashlib import sha256
import itertools
from pathlib import Path
from random import Random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import extract_queries

SEEDS = {'A':837209,'B':1753381,'C':6235579}
RATES = ((6,8,8),(10,10,11),(13,13,13),(15,16,16))
TRANSFER = ((8,8,9),(11,12,12),(14,14,14),(16,17,17))
BINS = ((10,19),(20,49),(50,130))
POS = ('regular','regular','near_indel','local_copy')
NEG = ('duplicate','opposed','no_return','half_return','window','broken','gap','other')
RC = str.maketrans('ACGT','TGCA')
ALT = {x:'ACGT'.replace(x,'') for x in 'ACGT'}
W = 1200


def design(panel,rng):
    reps = 1 if panel=='A' else 3
    n = 96*reps
    def spread(choices,count):
        values = list(choices)*(count//len(choices)+1)
        rng.shuffle(values)
        return values[:count]
    prior = []
    for g in 'UV':
        states = spread(POS,3*n//4)+spread(NEG,n//4)
        rng.shuffle(states)
        prior.append(states)
    records = []
    for cases in (POS,NEG):
        categories = list(cases)*(n//2//len(cases))
        rng.shuffle(categories)
        for tier in range(4):
            counts = list(range(4))*(3*reps)
            rng.shuffle(counts)
            for bounds,side,state,_ in itertools.product(BINS,'+-','FJ',range(reps)):
                records.append((tier,bounds,side,state,counts.pop(),
                                prior[0].pop(),prior[1].pop(),categories.pop()))
    rng.shuffle(records)
    return records


def change(rng,seq,rate):
    return ''.join(rng.choice(ALT[b]) if rng.random()<rate else b for b in seq)


def mutate(rng,root,rate,outer):
    def side(seq):
        return ''.join(change(rng,seq[a:b],rate*scale) for a,b,scale in
                       ((0,150,1),(150,260,.35),(260,625,1),(625,795,.35),
                        (795,1400,1),(1400,len(seq),outer)))
    return side(root[0]),change(rng,root[1],rate),side(root[2])


def small_indels(rng,seq):
    # A few changes within each original query window and its outer neighborhood.
    for i in sorted(rng.sample(range(28,len(seq)-20),rng.randint(5,13)),reverse=True):
        if rng.random()<.5:
            seq = seq[:i]+seq[i+1:]
        else:
            seq = seq[:i]+rng.choice('ACGT')+seq[i:]
    return seq


def save(path,header,data):
    with path.open('x') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(data)


def generate(path,panel):
    rng = Random(SEEDS[panel])
    path.mkdir(parents=True)
    fasta = path/'fasta'
    fasta.mkdir()
    assemblies = defaultdict(list)
    templates,bridges,truth = [],[],[]
    outer = .70 if panel=='C' else .55
    rates = TRANSFER if panel=='C' else RATES
    for i,(tier,bounds,zstrand,zform,nseeds,cu,cv,cz) in enumerate(design(panel,rng)):
        key = f'L{i:05d}'
        length = rng.randint(*bounds)
        gc = rng.uniform(.27,.64) if panel=='C' else rng.uniform(.34,.58)
        def bases(n):
            return ''.join(rng.choices('ACGT',(1-gc,gc,gc,1-gc),k=n))
        root = (bases(5650),bases(length),bases(5650))
        p1,p2,p3 = [x/100 for x in rates[tier]]
        first = mutate(rng,root,p1,outer)
        second = mutate(rng,first,p2,outer)
        direct = rng.sample('ABCD',4)
        present = set(rng.sample('MNP',nseeds))
        for g in 'ABCDMNPUVZ':
            strand = zstrand if g=='Z' else rng.choice('+-')
            form = zform if g=='Z' else ('FFJJ'[direct.index(g)] if g in direct else rng.choice('FJ'))
            case = {'U':cu,'V':cv,'Z':cz}.get(g,'regular')
            if g in direct:
                part = mutate(rng,root,rng.uniform(.02,.055),outer)
            elif g in 'MNP':
                part = mutate(rng,first,rng.uniform(.02,.05),outer)
            elif g in 'UV':
                part = mutate(rng,second,rng.uniform(.018,.042),outer)
            else:
                part = mutate(rng,second,p3,outer)
            left = small_indels(rng,part[0])[::-1]
            right = small_indels(rng,part[2])
            full = part[1]
            body = full if form=='F' else ''
            def emit(l,m,r):
                name = f's{rng.getrandbits(63):016x}'
                l = bases(rng.randint(20,180))+l
                r = r+bases(rng.randint(20,180))
                seq = l+m+r
                a = len(l)
                if strand=='-':
                    seq = seq.translate(RC)[::-1]
                    a = len(r)
                assemblies[g].append((name,seq))
                return name,a,a+len(m)
            if case=='near_indel':
                j = rng.randint(3,11)
                extra = bases(rng.randint(1,4))
                if rng.random()<.5:
                    left = left[:-j]+extra+left[-j:]
                else:
                    right = right[:j]+extra+right[j:]
            if case=='local_copy':
                reach = rng.randint(180,460)
                emit(bases(600)+left[-reach:],body,right[:reach]+bases(600))
            if case in ('duplicate','opposed'):
                emit(left,body if case=='duplicate' else (full if form=='J' else ''),right)
            if case in ('no_return','half_return','window'):
                reach = rng.randint(700,1120) if case=='window' else 1270
                direction = rng.choice('LR')
                if case!='half_return' or direction=='L':
                    left = bases(len(left)-reach)+left[-reach:]
                if case!='half_return' or direction=='R':
                    right = right[:reach]+bases(len(right)-reach)
            if case=='gap':
                body = 'N'*rng.randint(120,520)
            if case=='other':
                body = bases(length+rng.randint(55,180))
            if case=='broken':
                emit(left,'','')
                position = emit('','',right)
            else:
                position = emit(left,body,right)
            if g in direct:
                templates.append((key,g,*position,strand,'.'))
            elif g in present:
                bridges.append((key,g,*position,strand,form,'A,B,C,D',1,'.'))
            elif g in 'UVZ':
                truth.append((key,g,case,int(case in POS),tier+1,nseeds,
                              f'{bounds[0]}-{bounds[1]}',strand,form,
                              *(position if case in POS else ('.',-1,-1))))
    for g,entries in assemblies.items():
        rng.shuffle(entries)
        assert len(set(k for k,seq in entries))==len(entries)
        with (fasta/(g+'.fa')).open('x') as out:
            for name,seq in entries:
                out.write(f'>{name}\n{seq}\n')
    save(path/'templates.tsv','locus_id genome_id contig start end strand mask',templates)
    save(path/'bridges.tsv','locus_id genome_id contig start end strand state sources strong mask',bridges)
    save(path/'groups.tsv','genome_id group_id',[(g,g) for g in 'MNPUVZ'])
    save(path/'truth.tsv','locus_id genome_id case valid tier seeds bin strand state contig start end',truth)
    extract_queries([path/'templates.tsv'],{g:fasta/(g+'.fa') for g in 'ABCD'},W,
                    path/'original.fa',path/'extraction.tsv')
    files = sorted(p for p in path.rglob('*') if p.is_file())
    with (path/'inputs.sha256').open('x') as out:
        for p in files:
            print(sha256(p.read_bytes()).hexdigest(),p.relative_to(path),sep='  ',file=out)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('panel',choices=SEEDS)
    args = p.parse_args()
    generate(args.output,args.panel)

"""Generate a fixed synthetic target and queries without reading any predictions."""
import argparse
import csv
import hashlib
import itertools
from pathlib import Path
import random

SEEDS = {'A':846217, 'B':380513, 'C':1218347}
SOURCES = ('A', 'B', 'C', 'D', 'E')
CALLABLE = ('ordinary', 'near_indel', 'partial_copy')
NEGATIVE = ('duplicate', 'opposed', 'broken', 'gap', 'other', 'window')
WIDTH = 1200
BINS = ((10,15), (16,29), (30,79), (80,220))
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
ALT = {x: 'ACGT'.replace(x, '') for x in 'ACGT'}


def forward(rng, seq, p):
    return ''.join(rng.choice(ALT[b]) if rng.random() < p else b for b in seq)


def flank(rng, seq, p, target):
    """Work outwards from a cut. Rate variation and small flanking indels."""
    result = []
    for i, b in enumerate(seq):
        rate = p
        if target and (180 <= i < 270 or 570 <= i < 705):
            rate = p*.33
        if i > 12 and rng.random() < (.007 if target else .003):
            if rng.random() < .5:
                continue
            result.append(rng.choice('ACGT'))
        result.append(rng.choice(ALT[b]) if rng.random() < rate else b)
    return ''.join(result)[:WIDTH]


def design(rng, transfer):
    rates = (11,17,23,29) if transfer else (8,16,24,32)
    conditions = []
    for p, bounds, strand, state in itertools.product(rates, BINS, '+-', 'FJ'):
        for case in CALLABLE*4 + NEGATIVE*2:
            conditions.append((p, bounds, strand, state, case))
    rng.shuffle(conditions)
    return conditions


def generate(root, panel):
    transfer = panel == "C"
    root.mkdir(parents=True)
    rng = random.Random(SEEDS[panel])
    targets, queries, templates, truth = [], [], [], []
    for n, (p, bounds, strand, state, case) in enumerate(design(rng,transfer)):
        locus = f'L{n:05d}'
        size = rng.randint(*bounds)
        gc = rng.uniform(.25,.65) if transfer else rng.uniform(.3, .6)

        def bases(length):
            return ''.join(rng.choices('ACGT', (1-gc,gc,gc,1-gc), k=length))

        def put(left, allele, right):
            label = f't{rng.getrandbits(63):016x}'
            a = bases(rng.randint(50,460))+left
            b = right+bases(rng.randint(50,460))
            seq = a+allele+b
            start = len(a)
            if strand == '-':
                seq = seq.translate(COMPLEMENT)[::-1]
                start = len(b)
            targets.append((label, seq))
            return label, start, start+len(allele)

        lbase, rbase, body = bases(WIDTH+80), bases(WIDTH+80), bases(size)
        sources = list(SOURCES)
        rng.shuffle(sources)
        for g, copy in zip(sources, 'FFJJ'+rng.choice(['', 'F', 'J'])):
            rate = rng.uniform(.02,.07)
            l = flank(rng,lbase,rate,False)[::-1]
            r = flank(rng,rbase,rate,False)
            part = forward(rng,body,rate) if copy == 'F' else ''
            assert len(l) == len(r) == WIDTH
            queries.append((locus+'.'+g, l+part+r))
            templates.append((locus,g,WIDTH,WIDTH+len(part),'.'))

        left = flank(rng,lbase,p/100,True)[::-1]
        right = flank(rng,rbase,p/100,True)
        full = forward(rng,body,p/100)
        allele = full if state == 'F' else ''
        inner = rng.randint(245,325)
        if case == 'near_indel':
            # Place the extra change on one side 3–11 bases from the cut.
            i, k = rng.randint(3,11), rng.randint(1,4)
            if rng.random() < .5:
                left = left[:-i]+bases(k)+left[-i:]
            else:
                right = right[:i]+right[i+k:]
        if case in ('partial_copy', 'window'):
            lspan,rspan = (rng.randint(150,750),rng.randint(150,750)) if transfer else (inner,inner)
            put(bases(WIDTH-lspan)+left[-lspan:], allele,
                right[:rspan]+bases(WIDTH-rspan))
        if case in ('duplicate','opposed'):
            other = allele if case == 'duplicate' else (full if state == 'J' else '')
            put(left,other,right)
        if case == 'broken':
            put(left,'','')
            put('','',right)
        elif case == 'gap':
            put(left[:-50],'N'*rng.randint(160,600),right[50:])
        elif case == 'other':
            put(left,bases(size+rng.randint(45,170)),right)
        elif case != 'window':
            placement = put(left,allele,right)
        valid = case in CALLABLE
        expected = placement if valid else ('.',-1,-1)
        truth.append((locus,case,p,f'{bounds[0]}-{bounds[1]}',size,strand,state,
                      int(valid),*expected))

    for path, seqs in [('genome.fa',targets),('query.fa',queries)]:
        rng.shuffle(seqs)
        assert len({k for k,_ in seqs}) == len(seqs)
        with (root/path).open('w') as f:
            for key, dna in seqs:
                f.write(f'>{key}\n{dna}\n')
    for path, cols, data in [('templates.tsv','locus_id genome_id start end mask',templates),
                             ('truth.tsv','locus_id case rate bin length strand state valid contig start end',truth)]:
        with (root/path).open('w') as f:
            rows = csv.writer(f, delimiter='\t', lineterminator='\n')
            rows.writerow(cols.split())
            rows.writerows(data)
    with (root/'inputs.sha256').open('w') as f:
        for path in ('genome.fa','query.fa','templates.tsv','truth.tsv'):
            print(hashlib.sha256((root/path).read_bytes()).hexdigest(), path, sep='  ',file=f)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--panel',choices=SEEDS,default='A')
    args = p.parse_args()
    generate(args.output,args.panel)

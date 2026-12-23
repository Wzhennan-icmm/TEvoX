"""Generate two artificial assemblies with known copy and host relationships."""
from pathlib import Path
import random
import sys

rng=random.Random(4122026)
def dna(n):
    return ''.join(rng.choices('ACGT',k=n))

def mutate(seq,p):
    return ''.join(rng.choice('ACGT'.replace(b,'')) if rng.random()<p else b for b in seq)

def rc(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]

out=Path(sys.argv[1])
out.mkdir()
levels=['D04','D12','D20','one_genome','tandem','source_flank','shared_flank',
        'masked','single','short','simple','shuffled']
genomes=['droYak2','droEre1']
with (out/'pairs.tsv').open('x') as pairs, (out/'positions.tsv').open('x') as positions, \
     (out/'bodies.fa').open('x') as fa, (out/'mask.tsv').open('x') as mask, \
     (out/'ancestral.tsv').open('x') as truth, (out/'droYak2.fa').open('x') as f1, \
     (out/'droEre1.fa').open('x') as f2:
    print('locus_id','left_id','right_id',sep='\t',file=pairs)
    print('locus_id','genome_id','contig','start','end','strand',sep='\t',file=positions)
    print('genome_id','contig','start','end',sep='\t',file=mask)
    for mode in levels:
        for j in range(16):
            locus=f'{mode}_{j:02d}'
            orig=dna(39 if mode=='short' else 180)
            if mode=='simple': orig='GTTA'*45
            print(locus,orig,sep='\t',file=truth)
            print(locus,locus+'.left',locus+'.right',sep='\t',file=pairs)
            for m,(g,seqfile) in enumerate(zip(genomes,[f1,f2])):
                pos=locus+'.seed'
                query=mutate(orig,.02)
                print('>'+locus+('.right' if m else '.left'),query,sep='\n',file=fa)
                seed, common=dna(370),dna(370)
                print('>'+pos,seed+query+dna(370),sep='\n',file=seqfile)
                print(locus,g,pos,370,370+len(query),'+',sep='\t',file=positions)
                if m and mode=='masked':
                    print(g,pos,400,420,sep='\t',file=mask)
                if m and mode=='one_genome': continue
                for r in range(1 if mode=='single' else 3):
                    copy=mutate(orig,int(mode[1:])/100 if mode.startswith('D') else .04)
                    if mode=='shuffled': copy=''.join(rng.sample(copy,len(copy)))
                    if r==1: copy=rc(copy)
                    if mode=='tandem': copy+=dna(60)+copy
                    head=seed if mode=='source_flank' else common if mode=='shared_flank' else dna(370)
                    print('>'+locus+'.copy'+str(r),head+copy+head[-6:]+dna(370),sep='\n',file=seqfile)

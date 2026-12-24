"""Generate an independent, deterministic tandem-contamination challenge."""
from pathlib import Path
import random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import write
from tevox_mosaic import ALLELES, digest


def simulate(out,holdout=False):
    out.mkdir()
    rng = random.Random(180553 if holdout else 180552)
    def dna(n):
        return ''.join(rng.choices('ACGT',weights=[3,2,2,3] if holdout else None,k=n))
    def drift(s,p):
        return ''.join(rng.choice('ACGT'.replace(x,'')) if rng.random()<p else x for x in s)
    def rc(s):
        return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    def tandem(n,k):
        unit = dna(k)
        while any((unit[:w]*k)[:k]==unit for w in range(1,k)) or len(set(unit))<3:
            unit = dna(k)
        return (unit*n)[:n]
    samples,truth,refs = [],[],{}
    kinds = ['TE04','TE12','TE20','RANDOM','TANDEM','TRACT']
    if holdout:
        kinds.extend(['TE_UNIT','TRACT10'])
    for kind in kinds:
        for i in range(32):
            n = ([22,27,33,39] if holdout else [24,30,36,42])[i//8]
            k = (i%10 if holdout else i%8)+3
            x = ('H%04d' if holdout else 'P%04d')%len(truth)
            name = 'model_%04d#DNA/Synthetic'%len(truth)
            reverse = i%2
            if kind=='TE_UNIT':
                model = drift(tandem(n,k),.08)
                ancestral = drift(model,.04)
            elif kind.startswith('TE'):
                model = dna(n)
                ancestral = drift(model,int(kind[2:])/100)
            elif kind=='RANDOM':
                model, ancestral = dna(n), dna(n)
            else:
                repeat = tandem(n,k)
                # Shared *periodic motif* in an unrelated reference, no shared
                # mutational history across the reference and query family.
                model = drift(repeat,.025) if kind.startswith('TRACT') else dna(n)
                ancestral = drift(repeat,.10 if kind=='TRACT10' else .025)
            refs[name] = dna(96)+(rc(model) if reverse else model)+dna(96)
            for species in ('a','b'):
                left,body,right = dna(120),drift(ancestral,.04),dna(120)
                if holdout and kind in ('TE04','TE12','TE20') and species=='b' and i%4==0:
                    body = body[:n//2]+body[n//2+1:]
                samples.append((x,species,species,left,body,right))
            truth.append((x,kind,n,k if kind in ('TRACT','TANDEM','TRACT10','TE_UNIT') else '.',
                          name if kind.startswith('TE') else '.','-' if reverse else '+'))
    write(out/'truth.tsv','locus_id source length unit target strand'.split(),truth)
    write(out/'alleles.tsv',ALLELES,samples)
    write(out/'members.tsv','reference family excluded strand size sha256'.split(),
          [(r,r,0,'+',1,digest(s)) for r,s in refs.items()])
    (out/'library.fa').write_text(''.join('>'+r+'\n'+s+'\n' for r,s in refs.items()))
    (out/'exclude.txt').write_text('')


if __name__=='__main__':
    simulate(Path(sys.argv[1]),len(sys.argv)>2 and sys.argv[2]=='holdout')

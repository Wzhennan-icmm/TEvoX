"""Challenge the caller on novel synthetic registers with real-library distractors."""
import random
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import write

def simulate(raw,out):
    out.mkdir()
    rng = random.Random(481936)
    alphabet = 'ACGT'

    def dna(n):
        return ''.join(rng.choices(alphabet,k=n))

    def mutate(seq,p):
        return ''.join(rng.choice(alphabet.replace(x,'')) if rng.random()<p else x for x in seq)

    expected,alleles,refs,blocked = [],[],[],[]
    for mode in ['15','25','35','background','excluded','related','host','competitor','short']:
        for j in range(24):
            key = 'T'+str(len(expected))
            name = 'SIM'+key
            n = 24 if mode=='short' else 160
            root = dna(n)
            left,right = dna(120),dna(120)
            ancestor = mutate(root,int(mode)/100 if mode.isdigit() else 0)
            ref = root if mode!='background' else dna(n)
            refs.append((name,left+ref+right))
            if mode=='competitor':
                refs.append((name+'b',dna(120)+ref+dna(120)))
            if mode=='excluded':
                blocked.append(name)
            expected.append((key,mode,name))
            for t in range(8):
                sample = 's'+str(t)
                group = 'g'+str(t//2)
                if mode=='related':
                    sample = 'rel'+sample
                    group = 'one'
                if mode=='short':
                    body = ancestor
                else:
                    body = mutate(ancestor,0.12 if mode.isdigit() else 0.02)
                    cut = rng.randrange(10,n-10)
                    body = body[:cut]+body[cut+rng.randrange(1,5):]
                a,b = (left,right) if mode=='host' else (dna(120),dna(120))
                alleles.append([key,sample,group,a,body,b])
    write(out/'truth.tsv',['locus_id','mode','source'],expected)
    write(out/'alleles.tsv','locus_id sample group left body right'.split(),alleles)
    with (out/'library.fa').open('w') as f:
        f.write((raw/'library.fa').read_text())
        for name,seq in refs:
            print('>'+name,seq,sep='\n',file=f)
    with (out/'exclude.txt').open('w') as f:
        f.write((raw/'exclude.txt').read_text())
        for name in blocked:
            print(name,file=f)
    with (out/'controls.fa').open('w') as f:
        print('>random_control',dna(1000),sep='\n',file=f)

if __name__=='__main__':
    simulate(*map(Path,sys.argv[1:]))

"""Recreate interrupted positives and deliberately discordant controls."""
import argparse
import random
from pathlib import Path
import sys
import csv

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_ancient as ancient

SEED = 142985
DNA = b'ACGT'


def design(library, blocked):
    rng = random.Random(SEED)
    pool = rng.sample([k for k,s in library.items() if k not in blocked and
                       len(s)>=600 and b'N' not in s], 288)

    def mutate(seq, p):
        return bytes(rng.choice(DNA.replace(bytes([b]),b'')) if rng.random()<p else b for b in seq)

    def insert(n):
        return bytes(rng.choices(DNA,k=n))

    for i,ref in enumerate(pool):
        scenario = ('insertion','deletion')[i//72] if i<144 else ('other','reversal','spacing')[(i-144)//48]
        rate = [18,24,30][i%3]
        n = [65,80][(i//3)%2]
        gap = [85,115][(i//6)%2]
        base = library[ref]
        offset = rng.randint(0,len(base)-500)
        r = offset+n+(gap if scenario=='deletion' else 0)
        left = mutate(base[offset:offset+n],rate/100)
        right = mutate(base[r:r+n],rate/100)
        middle = b'' if scenario=='deletion' else insert(gap)
        other = right
        if scenario=='other':
            other = mutate(base[r+225:r+225+n],rate/100)
        a = mutate(left+middle+right,.03)
        mid = insert(gap+100) if scenario=='spacing' else middle
        b = mutate(other+mid+left if scenario=='reversal' else left+mid+other,.03)
        yield f'case{i:03}',scenario,ref,rate,n,gap,a,b.translate(bytes.maketrans(DNA,b'TGCA'))[::-1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['library','excluded','scanner','output']:
        p.add_argument('--'+name,required=True,type=Path)
    args = p.parse_args()
    library = ancient.sequences(args.library)
    blocked = set(args.excluded.read_text().split())
    d = args.output
    d.mkdir(parents=True,exist_ok=False)
    pairs, data, truth = {},{},[]
    with (d/'split.fa').open('wb') as fa:
        for k,label,ref,rate,n,gap,a,b in design(library,blocked):
            pairs[k]=(k+'.a',k+'.b')
            for key,seq in zip(pairs[k],(a,b)):
                data[key]=seq
                fa.write(b'>'+key.encode()+b'\n'+seq+b'\n')
            truth.append([k,label,ref,rate,n,gap])
    with (d/'split-pairs.tsv').open('w') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow(ancient.HEADER)
        writer.writerows([k,a,b] for k,(a,b) in pairs.items())
    print('Recomputing alpha.10',flush=True)
    with (d/'split-truth.tsv').open('w') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow(['locus_id','scenario','reference','rate','island','gap','status','exact','leads'])
        for entry,(row,passing) in zip(truth,ancient.screen(library,data,pairs,blocked,args.scanner.resolve())):
            assert row[0]==entry[0]
            writer.writerow(entry+[row[3],int(row[3]=='REVIEW' and entry[2] in passing),row[5]])


if __name__=='__main__':
    main()

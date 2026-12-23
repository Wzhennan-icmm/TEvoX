"""Intersect the reciprocal 2025 pairs with old annotations at the projected locus."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import subprocess

from expand import CARRIERS, OPT, emit
from expand_pairs import flankpairs
from library import read, fasta


def remap(args, sp, old, ids):
    path=args.output/(old+'.fa')
    oldfa=args.fly/(old+'.fa')
    tracks=defaultdict(list)
    with (args.merged/(old+'.bed')).open() as f:
        for c,a,b,member,_,strand,fam,cls in csv.reader(f,delimiter='\t'):
            tracks[c].append((int(a),int(b),fam))
    with path.open('xb') as out:
        for key,seq in fasta(args.anchors/(sp+'.fa')).items():
            if key[:-1] in ids:
                out.write(b'>'+key.encode()+b'\n'+seq+b'\n')
    paf=args.output/(old+'.paf')
    with paf.open('xb') as out:
        subprocess.run(['minimap2',*OPT,str(oldfa),str(path)],stdout=out,check=True)
    match={}
    for lid,c,a,b,s,n in flankpairs(paf):
        if n<40:
            continue
        overlapping=sorted(set(fam for x,y,fam in tracks[c] if
                               min(y,b)-max(x,a) >= .5*(b-a)))
        match[lid]=(c,a,b,','.join(overlapping) or '.')
    return match


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['fly','anchors','merged','pairs','output']:
        p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    args.output.mkdir(parents=True)
    pairs=list(read(args.pairs/'pairs.tsv'))
    shared={r['yak'] for r in read(args.pairs/'shared.tsv')}
    yak=remap(args,'Dyak','droYak2',{r['yak'] for r in pairs})
    ere=remap(args,'Dere','droEre1',{r['ere'] for r in pairs})
    evidence=[]
    for r in pairs:
        a,b=r['yak'],r['ere']
        y=yak.get(a,['.']*4)
        e=ere.get(b,['.']*4)
        blocked=any('DNAREP1' in f.upper() or 'TART' in f.upper() for f in [y[3],e[3]])
        evidence.append((a,b,*y,*e,int(a in shared),int(blocked)))
    print(Counter((r[-2],r[-1]) for r in evidence))
    emit(args.output/'overlap.tsv','yak ere yak_ctg yak_start yak_end yak_labels '
         'ere_ctg ere_start ere_end ere_labels shared_reference excluded_overlap',evidence)


if __name__=='__main__':
    main()

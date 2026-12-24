"""Keep alternate assembly support separate from the original mapping veto."""
from pathlib import Path
import sys
from empty import reciprocal, load_paf, read, write


def run(v,out):
    targets=('biarmipes','suzukii','kikkawai')
    models=('yakGCA','yakGCF','ereGCA','ereGCF')
    reference={r['genome_id']:r for r in read(v/'carriers/return/calls.tsv')
               if r['locus_id']=='U000824' and r['state']=='F'}
    rows=[]
    for g in models:
        hits=load_paf(v/'rescue'/(g+'.paf.gz'))
        for target in targets:
            ok=reciprocal(hits,reference[g],'U000824',target)
            rows.append((g,target,'PASS' if ok else 'UNKNOWN'))
    write(out/'returns.tsv',['carrier','target','paired'],rows)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

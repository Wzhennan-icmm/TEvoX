"""Propose host chains interrupted by candidate long alleles, before any repeat annotation."""
from collections import defaultdict
from pathlib import Path
import csv
import sys


def run(folder):
    for ref in ('dm6','droSec1','droSim1'):
        for carrier in ('droYak2','droEre1'):
            records=defaultdict(list)
            with (folder/(ref+'_'+carrier+'.paf')).open() as f:
                for r in csv.reader(f,delimiter='\t'):
                    if 'tp:A:P' not in r or not 40<=int(r[11])<255:
                        continue
                    n,a,b,x,y=[int(r[i]) for i in [1,2,3,7,8]]
                    if min(b-a,y-x)<650:
                        continue
                    if r[4]=='-':
                        a,b=n-b,n-a
                    records[r[0],r[5],r[4]].append((a,b,x,y,int(r[11])))
            for (query,target,sense),rows in sorted(records.items()):
                rows.sort()
                for i,(a,b,x,y,mq) in enumerate(rows):
                    for p,r,m,w,mp in rows[i+1:]:
                        delta=p-b
                        if delta>500:
                            break
                        if delta< -500 or not 180<=m-y-delta<=12000:
                            continue
                        print(ref,query,b,p,carrier,target,y,m,sense,min(mq,mp),sep='\t')


if __name__=='__main__':
    run(Path(sys.argv[1]))

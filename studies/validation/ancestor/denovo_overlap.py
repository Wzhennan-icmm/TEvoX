"""Audit gap probes against assembly-first islands, and extract exploratory singletons."""
from bisect import bisect_left
from collections import defaultdict
import csv
from itertools import accumulate
from pathlib import Path
import sys

def read(path):
    with path.open() as stream:
        yield from csv.DictReader(stream,delimiter='\t')

def candidates(islands, all_panel, main, target):
    intervals=defaultdict(list)
    for r in read(islands):
        intervals[r['contig']].append((int(r['start']),int(r['end']),r['other'],int(r['x']),int(r['y'])))
    index={}
    for c,vals in intervals.items():
        vals.sort()
        index[c]=vals,[a for a,*_ in vals],list(accumulate((b for a,b,*_ in vals),max))
    primary={r['locus_id'] for r in read(main)}
    deltas=defaultdict(dict)
    for r in read(all_panel):
        deltas[r['locus_id']][r['genome_id']]=(r['contig'],int(r['start']),int(r['end']))
    extra=set()
    with target.open('x',newline='') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow('locus_id panel contig start end yakuba_bp erecta_bp half_yakuba half_erecta'.split())
        for lid,values in deltas.items():
            c,x,y=values['droYak2']
            d,u,v=values['droEre1']
            ordered,starts,ends=index.get(c,([],[],[]))
            for a,b,other,g,h in ordered[bisect_left(ends,x+1):bisect_left(starts,y)]:
                n=min(y,b)-max(x,a)
                m=max(0,min(v,h)-max(u,g)) if other==d else 0
                if n<=0:
                    continue
                single=lid not in primary
                table.writerow([lid,'single' if single else 'main',c,a,b,n,m,
                                int(2*n>=max(y-x,b-a)),int(2*m>=max(v-u,h-g))])
                if single: extra.add(lid)
    return extra


def subset(folder,selected,out):
    out.mkdir()
    for name in ['positions.tsv','pairs.tsv']:
        with (folder/name).open() as src,(out/name).open('x') as dest:
            dest.write(next(src))
            for row in src:
                if row.split('\t')[0] in selected:
                    dest.write(row)
    qs={r[side] for r in read(out/'pairs.tsv') for side in ['left_id','right_id']}
    with (folder/'bodies.fa').open() as src, (out/'bodies.fa').open('x') as dest:
        keep=False
        for line in src:
            if line.startswith('>'):
                keep=line[1:].strip() in qs
            if keep: dest.write(line)

if __name__=='__main__':
    islands,all_input,main,target=map(Path,sys.argv[1:5])
    selected=candidates(islands,all_input if all_input.is_file() else all_input/'positions.tsv',main if main.is_file() else main/'positions.tsv',target)
    if len(sys.argv)>5:
        subset(all_input,selected,Path(sys.argv[5]))
    print('additional single-absence probes',len(selected))

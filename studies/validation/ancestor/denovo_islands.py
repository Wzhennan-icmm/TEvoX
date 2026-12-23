"""Select unlabeled source islands, vet masks and produce two native probes."""
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from itertools import accumulate
from pathlib import Path
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_orthology import sequences

def table(path):
    with path.open() as stream:
        yield from csv.DictReader(stream,delimiter='\t')

root, islands, mask, out = map(Path,sys.argv[1:])
out.mkdir()
ranges=defaultdict(list)
for r in table(mask):
    ranges[r['genome_id'],r['contig']].append((int(r['start']),int(r['end'])))
for key, rows in ranges.items():
    rows.sort()
    ranges[key]=[r[0] for r in rows],list(accumulate((r[1] for r in rows),max))
def masked(g,c,a,b):
    starts,ends=ranges.get((g,c),([],[]))
    i=bisect_right(starts,b-1)
    return i>0 and ends[i-1]>a

queries=list(table(islands))
freq=Counter((r['contig'],r['start'],r['end']) for r in queries)
dna={g:sequences(root/(g+'.fa')) for g in ('droYak2','droEre1')}
n=0
with (out/'pairs.tsv').open('x') as pairs, (out/'positions.tsv').open('x') as positions, (out/'bodies.fa').open('xb') as fa:
    print('locus_id','left_id','right_id',sep='\t',file=pairs)
    print('locus_id','genome_id','contig','start','end','strand',sep='\t',file=positions)
    for r in sorted(queries,key=lambda r:(-int(r['support']),r['contig'],int(r['start']))):
        if freq[r['contig'],r['start'],r['end']]!=1:
            continue
        coords=[('droYak2',r['contig'],int(r['start']),int(r['end'])),
                ('droEre1',r['other'],int(r['x']),int(r['y']))]
        if any(masked(g,c,a,b) or re.search(b'[^ACGT]',dna[g][c][a:b]) for g,c,a,b in coords):
            continue
        n+=1
        lid=f'I{n:05d}'
        print(lid,lid+'.droYak2',lid+'.droEre1',sep='\t',file=pairs)
        for g,c,a,b in coords:
            print(lid,g,c,a,b,'+',sep='\t',file=positions)
            fa.write(f'>{lid}.{g}\n'.encode()+dna[g][c][a:b]+b'\n')
        if n==240: break
print('probes',n)

"""Split the unmasked second pass across three workers, skipping already vetoed loci."""
from pathlib import Path
import csv
import sys
d = Path(sys.argv[1])
with (d/'dual.yes.tsv').open() as f:
    excluded = {r[0].split('.')[0] for r in csv.reader(f,delimiter='\t')
                if float(r[8])<=1e-8 and float(r[9])>=85
                and int(r[4])-int(r[3])+1>=.70*int(r[2])}
hits = [[],[],[]]
rank = 0
with (d/'bodies.fa').open() as f:
    for head in f:
        seq = next(f)
        if not head.startswith('>'):
            raise ValueError('expected one line per sequence')
        if head[1:].split('.')[0] not in excluded:
            hits[rank%3].append(head+seq)
            rank += 1
for i,records in enumerate(hits):
    (d/'splits'/f'{i}.fa').write_text(''.join(records))
print('DUST veto',len(excluded),'remaining queries',rank)

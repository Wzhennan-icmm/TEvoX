"""Preserve the alpha.8 interval order. P is the priority subset, C is the rest."""
import csv
from pathlib import Path
import sys


def candidates():
    labels = {}
    for table, prefix in [('priority','P'), ('candidates','C')]:
        with Path(__file__).with_name(table+'.tsv').open() as f:
            for i,r in enumerate(csv.DictReader(f,delimiter='\t'),1):
                labels.setdefault(tuple(r.values()), (f'{prefix}{i:02d}', r))
    if len(labels) != 134 or sum(k.startswith('P') for k,r in labels.values()) != 14:
        raise ValueError('candidate count mismatch')
    return dict(labels.values())


if __name__ == '__main__':
    for k in ('yak','ere'):
        with (Path(sys.argv[1])/('D'+k+'.bed')).open('x') as f:
            for name,r in candidates().items():
                print(*(r[k+'_'+key] for key in ['contig','start','end']), name, sep='\t', file=f)

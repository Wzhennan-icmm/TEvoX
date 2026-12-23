"""Diagnostic counts, including ascertainment near the 134 historical intervals."""
from collections import Counter
from pathlib import Path
import sys
from indels_pairs import read
from indels_filter import candidates


def run(folder):
    old=candidates()
    records=list(read(folder/'main'/'positions.tsv'))
    for margin in (0,50000):
        ids={r['locus_id'] for r in records}
        for r in records:
            p='yak' if r['genome_id']=='droYak2' else 'ere'
            for x in old.values():
                if (x[p+'_contig']==r['contig'] and int(x[p+'_end'])+margin>int(r['start'])
                       and int(x[p+'_start'])-margin<int(r['end'])):
                    ids.discard(r['locus_id'])
                    break
        follow=[r['locus_id'] for r in read(folder/'outgroups.tsv')
                if r['locus_id'] in ids and r['verified_J']!='.']
        print('outside historical intervals',margin,len(ids),follow)
    for label in ('alias','masked'):
        rows=list(read(folder/f'elegans_{label}.tsv'))
        duplicates=Counter(x['contig'] for x in rows)
        if max(duplicates.values())>1:
            raise ValueError('multiple chromosome matches')
        spacers=sum(x['chromosome']==y['chromosome'] and int(x['end'])+1000==int(y['start'])
                    for x,y in zip(rows,rows[1:]))
        print('elegans',label,len(rows),sum(int(x['length']) for x in rows),
              Counter(r['strand'] for r in rows),spacers)


if __name__=='__main__':
    run(Path(sys.argv[1]))

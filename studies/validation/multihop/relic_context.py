"""Inspect every successful forward GCA projection, including rejected round trips."""
from collections import defaultdict
from argparse import ArgumentParser
import csv
from pathlib import Path
from copy_summary import digest, keyed, table
from copy_host import coverage

ASSEMBLIES = ['GCA_047112585','GCA_047116545']


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--source', type=Path, help='alpha.13 renew/ directory for initial extraction')
    a = p.parse_args()
    targets = [(g,k,r) for g in ASSEMBLIES for k,r in keyed(a.archive/g/'audit.tsv').items()
               if r['contig']!='.']
    records = defaultdict(list)
    if a.source:
        regions = defaultdict(list)
        for _,_,r in targets:
            regions[r['contig']].append((int(r['start']),int(r['end'])))
        with (a.source/'te.bed').open() as f, (a.archive/'overlap.bed').open('x') as out:
            for line in f:
                _,c,x,y,_ = line.split('\t')
                if any(int(x)<b+1200 and int(y)>u-1200 for u,b in regions[c]):
                    out.write(line)
        (a.archive/'chromosomes.tsv').write_bytes((a.source/'chromosomes.tsv').read_bytes())
        (a.archive/'te.sha256').write_text(digest(a.source/'te.bed')+'  te.bed\n')
    with (a.archive/'chromosomes.tsv').open() as f:
        chrom = {r['contig']:r['element'] for r in csv.DictReader(f,delimiter='\t')}
    with (a.archive/'overlap.bed').open() as f:
        for _,c,x,y,family in csv.reader(f,delimiter='\t'):
            records[c].append((int(x),int(y),family))
    rows = []
    for g,k,r in targets:
        c, x, y = r['contig'],int(r['start']),int(r['end'])
        covered = [coverage(records[c],b,e) for b,e in [(x,y),(x-1200,x),(y,y+1200)]]
        inside = ','.join(f'{fam}@{b}-{e}' for b,e,fam in records[c] if b<=x and e>=y)
        clean = c in chrom and covered[0]>=.8*(y-x) and max(covered[1:])<=240
        rows.append(dict(assembly=g,locus_id=k,contig=c,start=x,end=y,element=chrom.get(c,'.'),
                         status=r['status'],body_bp=covered[0],left_bp=covered[1],right_bp=covered[2],
                         enclosed=inside or '.',distinct_boundary=int(clean)))
    table(a.out/'context.tsv',rows)


if __name__=='__main__':
    main()

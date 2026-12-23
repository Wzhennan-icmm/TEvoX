"""Prepare oriented full and native short query windows for the surviving multi-control loci."""
from pathlib import Path
import sys
from indels_pairs import read,table


def run(d,out):
    fields='locus_id genome_id contig start end strand'
    rows=[tuple(r[k] for k in fields.split()) for r in read(d/'main'/'positions.tsv')]
    ids={r[0] for r in rows}
    for r in read(d/'candidates.tsv'):
        if r['locus_id'] in ids:
            cut=(int(r['left'])+int(r['right']))//2
            rows.append((r['locus_id'],r['control'],r['chrom'],cut,cut,r['y_sense']))
    table(out/'templates.tsv',fields,sorted(rows))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

"""Extreme sensitivity filter for short, untyped indels.

Drop any locus with a body shorter than 16 bp, or an exact 16-mer from
either excluded family on either strand, even if this may occur by chance.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from indels import fasta, rows


def screen(bodies, queries, width=16):
    blocked = {r[0]:r[5] for r in rows(bodies/'bodies.tsv') if r[5] in ('DNAREP1_DM','TART_DV')}
    if set(blocked.values()) != {'DNAREP1_DM','TART_DV'}:
        raise ValueError('both family masks required')
    hits, words = defaultdict(set), defaultdict(set)
    for key, seq in fasta(queries).items():
        locus = key.split('.')[0]
        if len(seq) < width:
            hits[locus].add('too_short')
        for strand in (bytes(seq), bytes(seq).translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]):
            for i in range(len(seq)-width+1):
                words[strand[i:i+width]].add(locus)
    for key, seq in fasta(bodies/'bodies.fa').items():
        if key not in blocked:
            continue
        seq = bytes(seq)
        for i in range(len(seq)-width+1):
            for k in words.get(seq[i:i+width], ()):
                hits[k].add(blocked[key])
    return hits


def run(args):
    vetoes = screen(args.bodies, args.input/'queries.fa')
    with (args.input/'calls.tsv').open() as f, args.output.open('x') as fo:
        table = csv.DictReader(f, delimiter='\t')
        writer = csv.DictWriter(fo, fieldnames=table.fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in table:
            if row['locus_id'] in vetoes:
                labels = set(row['mask'].split(',')) | vetoes[row['locus_id']]
                row['mask'] = ','.join(sorted(labels- {'.'}))
            writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('input', 'output', 'bodies'):
        parser.add_argument('--'+arg, required=True, type=Path)
    run(parser.parse_args())

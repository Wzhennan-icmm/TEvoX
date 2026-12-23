"""Search a contiguously joined pair of flanks against a whole assembly."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_direct import align, choose, FIELDS, WINDOW


def search(audit, db, blastn, output):
    with (audit/'audit.tsv').open() as f:
        cohort = {r['query']: r for r in csv.DictReader(f, delimiter='\t')
                  if r['state'] == 'EMPTY_SITE_CONFIRMED'}
    flanks = {}
    with (audit/'flanks.fa').open() as f:
        for line in f:
            if line.startswith('>'):
                name = line[1:].strip()
                flanks[name] = ''
            else:
                flanks[name] += line.strip().upper()
    output.mkdir(parents=True)
    fasta = output/'joined.fa'
    with fasta.open('x') as f:
        for q in cohort:
            seq = flanks[q+'L'][-WINDOW:] + flanks[q+'R'][:WINDOW]
            if len(seq) != 2*WINDOW:
                raise ValueError('incomplete flanks')
            print('>'+q, seq, sep='\n', file=f)
    flags = ['-task','blastn','-word_size','9','-evalue','1e-6','-dust','yes',
             '-max_target_seqs','1000','-num_threads','2','-outfmt','6 '+FIELDS]
    subprocess.run([blastn, *flags, '-query', str(fasta), '-db', str(db),
                    '-out', str(output/'hits.tsv')], check=True)
    (output/'options.json').write_text(json.dumps(flags))


def assess(audit, hits, output):
    from collections import Counter, defaultdict
    records = defaultdict(list)
    with hits.open() as f:
        for line in f:
            fields = line.rstrip().split('\t')
            hit = align(fields)
            if hit:
                records[fields[0]].append(hit)
    counts = Counter()
    with output.open('x', newline='') as stream, (audit/'audit.tsv').open() as f:
        write = csv.writer(stream, delimiter='\t', lineterminator='\n').writerow
        write('locus_id informative contig strand cut bits gaps offset result'.split())
        for r in csv.DictReader(f, delimiter='\t'):
            if r['state'] != 'EMPTY_SITE_CONFIRMED':
                continue
            candidates = records[r['query']]
            detail, offset, status = choose(candidates, r)
            write([r['locus_id'], r['informative'], *detail, offset, status])
            counts[status] += 1
    print(dict(counts))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit', type=Path, required=True)
    p.add_argument('--db', type=Path, required=True)
    p.add_argument('--blastn', default='blastn')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    search(args.audit, args.db, args.blastn, args.output)
    assess(args.audit, args.output/'hits.tsv', args.output/'result.tsv')

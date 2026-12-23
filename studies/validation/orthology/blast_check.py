#!/usr/bin/env python3
"""Separate direct blastn test of all additional empty sites in the outgroup."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import subprocess

FIELDS = "qseqid qlen sseqid qstart qend sstart send length gaps bitscore evalue"


def extract(cohort, path, dest):
    found = set()
    with path.open() as inp, dest.open('x') as out:
        take = False
        for line in inp:
            if line.startswith('>'):
                q = line[1:].strip()
                take = q[:-1] in cohort
                if take:
                    if q in found or q[-1] not in 'LR':
                        raise ValueError('bad query FASTA')
                    found.add(q)
            if take:
                out.write(line)
    if len(found) != len(cohort)*2:
        raise ValueError('missing queries')


def placements(path):
    candidates = defaultdict(list)
    with path.open() as f:
        for line in f:
            q, n, c, a, b, x, y, length, gaps, bits, ev = line.split()
            a, b, x, y = map(int, (a, b, x, y))
            if a > b:
                raise ValueError('expected forward query coordinates')
            left = q.endswith('L')
            clip = int(n)-b if left else a-1
            if clip > 40 or int(length)-int(gaps) < 80 or float(ev) > 1e-6:
                continue
            # BLAST uses 1-based inclusive positions. Project the proximal
            # query boundary to a 0-based cut on the target's forward strand.
            if y >= x:
                cut = y+clip if left else x-1-clip
            else:
                cut = y-1-clip if left else x+clip
            candidates[q].append((float(bits), c, '+' if y >= x else '-', cut, clip))
    return candidates


def choose(hits):
    if not hits:
        return ('MISSING', '.', '.', '.', '.', '.')
    best = max(hits)
    score, c, strand, pos, _ = best
    for other, chrom, sense, cut, clip in hits:
        if score-other <= 10 and ((c, strand) != (chrom, sense) or abs(pos-cut) > 100):
            return ('AMBIGUOUS', *best)
    return ('PLACED', *best)


def classify(row, left, right):
    if left[0] != 'PLACED' or right[0] != 'PLACED':
        return 'UNRESOLVED', '.'
    if left[2:4] != right[2:4] or left[2:4] != (row['contig'], row['strand']):
        return 'LOCATION_CONFLICT', '.'
    a, b = (left[4], right[4]) if row['strand'] == '+' else (right[4], left[4])
    if max(abs(a-int(row['start'])), abs(b-int(row['end']))) > 100:
        return 'LOCATION_CONFLICT', b-a
    return ('NEAR_JOIN' if abs(b-a) <= 12 else 'POSITION_ONLY'), b-a


def compare(audit, out, db, executable):
    with (audit/'audit.tsv').open() as f:
        cohort = {r['query']: r for r in csv.DictReader(f, delimiter='\t')
                  if r['state'] == 'EMPTY_SITE_CONFIRMED'}
    if len(cohort) != 151:
        raise ValueError('expected the full sample of 151 outgroup empty sites')
    out.mkdir(parents=True)
    queries = out/'empty.fa'
    extract(cohort, audit/'flanks.fa', queries)
    result = out/'hits.tsv'
    subprocess.run([executable, '-task', 'blastn', '-word_size', '9', '-evalue', '1e-6',
                    '-dust', 'yes', '-max_target_seqs', '1000', '-query', str(queries),
                    '-db', str(db), '-num_threads', '2', '-outfmt', '6 '+FIELDS,
                    '-out', str(result)], check=True)
    candidates = placements(result)
    counts = {'all': Counter(), 'informative': Counter()}
    with (out/'audit.tsv').open('x', newline='') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        cols = [side+'_'+s for side in 'LR' for s in 'status bits contig strand cut clip'.split()]
        write(['locus_id', 'informative', 'pattern', *cols, 'gap', 'result'])
        for q, row in cohort.items():
            left, right = (choose(candidates[q+side]) for side in 'LR')
            label, gap = classify(row, left, right)
            write([row['locus_id'], row['informative'], row['pattern'], *left, *right, gap, label])
            counts['all'][label] += 1
            if row['informative'] == '1':
                counts['informative'][label] += 1
    (out/'summary.json').write_text(json.dumps(counts, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--audit', type=Path, required=True, help='audit_outgroup.py output')
    ap.add_argument('--db', type=Path, required=True, help='whole droAna2 BLAST database with original IDs')
    ap.add_argument('--blastn', default='blastn')
    ap.add_argument('--output', type=Path, required=True, help='new output directory')
    args = ap.parse_args()
    compare(args.audit, args.output, args.db, args.blastn)

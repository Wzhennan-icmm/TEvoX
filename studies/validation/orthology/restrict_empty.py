#!/usr/bin/env python3
"""Mask new droAna2 empty calls lacking direct BLAST near-join evidence."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path


def run(states, checks, output):
    with checks.open() as f:
        audit = {r['locus_id']: r['result'] for r in csv.DictReader(f, delimiter='\t')}
    if len(audit) != 151:
        raise ValueError('expected all 151 empty-site audit rows')
    counted = Counter()
    with gzip.open(states, 'rt') as inp, gzip.open(output, 'xt', compresslevel=3) as dest:
        header = inp.readline()
        dest.write(header)
        fields = header.rstrip().split('\t')
        for line in inp:
            if '\tdroAna2\tEMPTY_SITE_CONFIRMED\t' not in line:
                dest.write(line)
                continue
            row = dict(zip(fields, line.rstrip('\n').split('\t')))
            if row['claimability_reason'] != 'BILATERAL_CHAIN':
                dest.write(line)
                continue
            result = audit.pop(row['locus_id'])
            counted[result] += 1
            if result == 'NEAR_JOIN':
                dest.write(line)
                continue
            row.update(state='UNCALLABLE', contig='.', start='.', end='.',
                       technical_state='UNCALLABLE', biological_state='UNKNOWN',
                       annotation_state='UNKNOWN', claim_type='NONE', claimable='false',
                       claimability_reason='MASKED_FOR_BLAST_AUDIT')
            dest.write('\t'.join(row[k] for k in fields)+'\n')
    if audit:
        raise ValueError('mismatched outgroup cohort')
    print(dict(counted))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--states', required=True, type=Path)
    p.add_argument('--blast', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    run(args.states, args.blast, args.output)

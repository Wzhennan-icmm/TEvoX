#!/usr/bin/env python3
"""Isolate the reverse-query offset effect while preserving both old rules.

The alpha.10 crossing reader walks EQX using qstart and qend in CIGAR order.
Supply these as *internal parser offsets* in a disposable input stream only.
The archived PAFs and historical scripts remain unmodified.
"""
import argparse
import csv
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'ancient'))
import crossings
import matching


def oriented(row):
    if row[4] == '-':
        n, q, last = map(int, row[1:4])
        return row[:2]+[str(n-last),str(n-q)]+row[4:]
    return row


def run(baseline, merged, output, original=False):
    names = [crossings.OUT] if original else [crossings.OUT]+crossings.EXTRA
    folder = baseline/('outer' if original else 'panel')
    with TemporaryDirectory(dir=output.parent) as tmp:
        offsets = Path(tmp)
        for name in names:
            key = name+'.paf.gz'
            with gzip.open(folder/key, 'rt') as f, gzip.open(offsets/key, 'wt', compresslevel=1) as out:
                for line in f:
                    if line.split('\t',5)[4] == '-':
                        line = '\t'.join(oriented(line.split('\t')))
                    out.write(line)
        crossings.score(offsets, merged, output, baseline/'indels/calls.tsv',
                        baseline/'short/calls.tsv', original=original)
    matching.run(merged, output/'audit.tsv', output/'matching.tsv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('baseline','merged','output'):
        parser.add_argument(arg, type=Path)
    parser.add_argument('--original', action='store_true', help='droAna2 k11 only')
    run(**vars(parser.parse_args()))

"""Isolate effects of direct verification and body quality in the strict graph."""
import argparse
import csv
import json
from pathlib import Path

from families import METADATA


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ['evidence','verified','combined','output']:
        p.add_argument('--'+arg, required=True, type=Path)
    p.add_argument('--target', default='droAna2')
    args = p.parse_args()
    rows = table(args.evidence)
    g = args.target
    fields = [k for k in rows[0] if k not in METADATA]
    if g not in fields:
        p.error('unknown target')
    failed = {r['locus_id'] for r in table(args.verified/'audit.tsv') if r['decision'] != 'SUPPORTED'}
    flags = json.loads((args.combined/'decisions.json').read_text())['decisions']
    args.output.mkdir(parents=True)
    for stage in ['masked','quality']:
        with (args.output/(stage+'.tsv')).open('x', newline='') as f:
            names = ['locus_id',*fields,'families','original_members','positions']
            w = csv.DictWriter(f, fieldnames=names, delimiter='\t', lineterminator='\n')
            w.writeheader()
            for row in rows:
                item = {k: row[k] for k in names}
                lid = item['locus_id']
                if stage == 'quality' and flags[lid] in ('CONSENSUS_DISAGREEMENT','BODY_QUALITY'):
                    continue
                if lid in failed:
                    if item[g] != '0':
                        raise ValueError('wrong graph or target')
                    item[g] = '?'
                    item['positions'] = ','.join(x for x in item['positions'].split(',')
                                                 if not x.startswith(g+'/'))
                w.writerow(item)


if __name__ == '__main__':
    main()

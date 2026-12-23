"""Run the local refinement on simulated input, without accessing truth."""
import argparse
import csv
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_junctions import locate


def run(cases, output):
    with cases.open() as stream, output.open('x') as out, output.with_suffix('.details').open('x') as log:
        print('case_id', 'cut', sep='\t', file=out)
        for row in csv.DictReader(stream, delimiter='\t'):
            r = locate(row['source'].encode(), int(row['te_start']), int(row['te_end']),
                       row['target'].encode(), int(row['predicted']))
            print(row['case_id'], r.cut if r.cut >= 0 else '.', sep='\t', file=out)
            print(row['case_id'], *r, sep='\t', file=log)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cases', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    run(args.cases, args.output)

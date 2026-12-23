"""Confirm double-source crossings with both distal neighborhoods."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_direct import SPAN, neighborhood
from polarity import SOURCE
from polarity_score import TARGETS, EXTERNAL, ADDITIONAL


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def report(args):
    targets = ADDITIONAL if args.additional else TARGETS
    outside = ADDITIONAL if args.additional else EXTERNAL
    loci = read(args.direct/'panel.tsv')
    choices = {(r['id'],r['target'],r['source']): r for r in read(args.direct/'audit.tsv')}
    args.output.mkdir(parents=True)
    states = {}
    with (args.output/'flanks.tsv').open('x') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        header = False
        for g in targets:
            paf = defaultdict(list)
            with (args.flanks/(g+'.paf')).open() as src:
                for line in csv.reader(src, delimiter='\t'):
                    paf[line[0]].append(line)
            for row in loci:
                lid = row['id']
                state = row[g]
                if state in 'FJ':
                    verified = []
                    for s in SOURCE:
                        hit = dict(choices[lid,g,s], L_bp=SPAN,R_bp=SPAN)
                        for side in 'LR':
                            result = neighborhood(hit, side, paf[f'{lid}.{s}.{side}'])
                            if not header:
                                write(['id','target','source','side','crossing',*result])
                                header = True
                            write([lid,g,s,side,state,*result.values()])
                            verified.append(result['status'])
                    if 'CONFLICT' in verified:
                        state = '!'
                    elif verified.count('MATCH') != 4:
                        state = '?'
                states[lid,g] = state
    with (args.output/'panel.tsv').open('x') as out:
        write = csv.writer(out,delimiter='\t',lineterminator='\n').writerow
        write(['id',*targets,'external_full','external_join'])
        for row in loci:
            lid = row['id']
            write([lid,*(states[lid,g] for g in targets),
                   *(sum(states[lid,g]==k for g in outside) for k in 'FJ')])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('direct','flanks','output'):
        p.add_argument('--'+name, required=True, type=Path)
    p.add_argument('--additional',action='store_true')
    report(p.parse_args())

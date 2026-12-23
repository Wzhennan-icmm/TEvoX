"""Near-boundary sensitivity search with the unchanged alpha.9 BLAST assay."""
import argparse
from pathlib import Path

from te_panel import TARGETS, read_fasta, records
from polarity import search


def run(args):
    if args.target and len(set(args.target)) != len(args.target):
        raise ValueError('duplicate target species')
    # When an audit is supplied, verify every called, conflicting, or
    # previously observed locus against all seven genomes.
    focus = None if args.audit is None else {
        r['locus_id'] for r in records(args.audit)
        if r['accepted'] != '?' or r['historical'] != '?' or 'CONFLICT' in r['status']
    }
    if args.follow_up:
        focus = {r['locus_id'] for r in records(args.follow_up)
                 if r['historical']=='?' and r['accepted']!='?'}
    args.output.mkdir(parents=True)
    with (args.output/'panel.fa').open('xb') as f:
        for key, seq in read_fasta(args.panel/'templates.fa').items():
            if focus is not None and key.split('.')[0] not in focus:
                continue
            if key.split('.')[-1] in ('full','join'):
                f.write(b'>'+key.encode()+b'\n'+seq+b'\n')
    for g in args.target or TARGETS:
        print(g,flush=True)
        search(argparse.Namespace(output=args.output, fly=args.fly, genomes=args.outer,
                                  species=g))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ('panel','output','fly','outer'):
        parser.add_argument('--'+k, type=Path, required=True)
    parser.add_argument('--target', action='append', choices=TARGETS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--audit', type=Path)
    mode.add_argument('--follow-up', type=Path)
    run(parser.parse_args())

#!/usr/bin/env python3
"""Replay a synthetic partition or an existing real_tree input panel in a new directory."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PY = [sys.executable, '-B']
FLIES = '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));'
PRIMATES = '(calJac4,((rheMac10,papAnu4),(ponAbe3,(gorGor6,(hg38,panTro6)))));'


def call(*args):
    subprocess.run(args, check=True)


def graph(args, panel, alignments, prefix, strict=False):
    opts = [] if args.split else ['--gzip-output']
    if strict:
        opts.append('--strict-junctions')
    call(args.tevox, 'graph', '--manifest', panel/'genomes.tsv', '--alignments', alignments,
         '--output', prefix, *opts)
    return Path(str(prefix) + ('.states.tsv' if args.split else '.states.tsv.gz'))


def simulate(args):
    panel = args.output/'inputs'
    if args.split == 'replicate':
        call(*PY, HERE/'replicate.py', '--output', panel)
    else:
        call(*PY, HERE/'challenge.py', '--split', args.split, '--output', panel)
    with (panel/'raw.paf').open('wb') as out:
        subprocess.run([args.minimap2, '-t2', '-x', 'asm20', '-c', '--eqx', '--secondary=no',
                        panel/'B.fa', panel/'A.fa'], check=True, stdout=out)
    (panel/'alignments.tsv').write_text('query_id\ttarget_id\tformat\tpath\nA\tB\tpaf\traw.paf\n')
    return panel, graph(args, panel, panel/'alignments.tsv', args.output/'raw')


def trees(states, folder, fly):
    outgroup, ref = ('droAna2', FLIES) if fly else ('calJac4', PRIMATES)
    for method in ('jaccard', 'quartet', 'groups', 'compatibility'):
        opts = ['--method', 'quartet' if method == 'groups' else method]
        if method == 'groups':
            opts.extend(['--quartet-coverage', 'groups'])
        call(*PY, ROOT/'scripts/tevox_tree.py', '--states', states, '--output', folder/method,
             '--bootstrap', '200', '--seed', '17', '--outgroup', outgroup, *opts)
        call(*PY, HERE.parent/'real_tree/score.py', '--reference', ref,
             '--tree', folder/(method+'.tree.nwk'), '--output', folder/(method+'.score.json'))


def run(args):
    dest = args.output
    dest.mkdir(parents=True)
    if args.split:
        panel, native = simulate(args)
        options = ['--target', 'B']
    else:
        panel, native = args.panel, args.panel/'native/states.tsv.gz'
        options = ['--scope', 'polymorphic']
    extra = dest/'probes'
    call(*PY, ROOT/'scripts/tevox_distant.py', '--manifest', panel/'genomes.tsv',
         '--alignments', panel/'alignments.tsv', '--states', native, '--output', extra,
         '--minimap2', args.minimap2, '--threads', str(args.threads), *options)
    if args.chains:
        call(*PY, HERE/'check_chains.py', '--chains', args.chains,
             '--calls', extra/'candidates.tsv', '--output', dest/'checked.tsv')
    for name in (('raw', 'strict', 'plus', 'combined') if args.split
                 else ('raw', 'plus', 'combined')):
        folder = dest/name
        folder.mkdir()
        if name == 'raw':
            states = native
        else:
            alignments = (panel if name == 'strict' else extra)/'alignments.tsv'
            states = graph(args, panel, alignments, folder/'graph', name != 'plus')
        if args.split:
            call(*PY, HERE/'score.py', '--truth', panel/'truth.tsv', '--states', states,
                 '--output', folder/'score.json')
        else:
            if name != 'raw':
                call(*PY, HERE/'compare_states.py', '--old', native, '--new', states,
                     '--output', folder/'delta.json')
            trees(states, folder, args.fly)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument('--split', choices=('dev', 'blind', 'replicate'))
    src.add_argument('--panel', type=Path, help='real_tree panel with original native/states.tsv.gz')
    ap.add_argument('--fly', action='store_true', help='use the six fly taxa instead of primates')
    ap.add_argument('--chains', type=Path, help='independent UCSC chain folder for --fly')
    ap.add_argument('--output', type=Path, required=True, help='new directory')
    ap.add_argument('--minimap2', default='minimap2')
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--tevox', default=str(ROOT/'tevox'))
    args = ap.parse_args()
    if (args.split and args.fly) or (args.chains and not args.fly):
        ap.error('use --chains with --panel and --fly')
    run(args)

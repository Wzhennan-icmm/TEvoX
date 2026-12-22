#!/usr/bin/env python3
"""Rerun the tree estimators on archived TE states, without realigning any genomes."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from compare import OUTGROUP, REFERENCES
from run_panel import sha
from score import score


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'results' / 'comparison'
TOOL = HERE.parents[2] / 'scripts' / 'tevox_tree.py'
FLAGS = {'jaccard': [], 'quartet': ['--method', 'quartet'],
         'groups': ['--method', 'quartet', '--quartet-coverage', 'groups']}


def replay(folder, dest, partition):
    group = 'flies' if partition == 'flies' else 'primates'
    states = folder / partition / 'joint.states.tsv.gz'
    digest = sha(states)
    for name, opts in FLAGS.items():
        archived = ARCHIVE / partition / (name + '.score.json')
        previous = json.loads(archived.read_text())
        if digest != previous['run']['input_sha256']:
            raise ValueError(f'unexpected state input for {partition}')
        output = dest / partition / name
        cmd = [sys.executable, '-B', str(TOOL), '--states', str(states),
               '--output', str(output), '--outgroup', OUTGROUP[group],
               '--seed', '17', '--bootstrap', '200', *opts]
        subprocess.run(cmd, check=True)
        tree = output.with_suffix('.tree.nwk')
        result = json.loads(output.with_suffix('.tree.json').read_text())
        if tree.is_file():
            stats = score(REFERENCES[group], tree.read_text().strip())
        else:
            stats = score(REFERENCES[group], taxa=','.join(result['taxa']))
        for field in ('true_positive', 'false_positive', 'false_negative', 'rf_distance', 'quartets'):
            if stats[field] != previous[field]:
                raise ValueError(f'{partition}/{name}: {field} differs from archived score')
        if previous['run']['output_sha256'] != result['output_sha256']:
            raise ValueError(f'{partition}/{name}: topology scores match but output hashes differ')
        print(partition, name, 'verified', stats['true_positive'], 'of',
              stats['reference_splits'], 'reference splits', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', required=True, type=Path, help='extracted validation data directory')
    p.add_argument('--output', required=True, type=Path, help='new output directory')
    p.add_argument('--partition', choices=('even', 'odd', 'flies'), action='append')
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    for part in dict.fromkeys(args.partition or ['even', 'odd', 'flies']):
        replay(args.data, args.output, part)

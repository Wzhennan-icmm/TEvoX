#!/usr/bin/env python3
"""Add the prespecified secondary coverage comparison on the same state file."""
import argparse
import json
from pathlib import Path
from compare import evaluate, REFERENCES
from sensitivity import run, tree
from run_panel import sha


def extra(folder, group):
    main = json.loads((folder / 'quartet.score.json').read_text())['run']
    if main['input_sha256'] != sha(folder / 'joint.states.tsv.gz'):
        raise ValueError('input state file changed')
    result = evaluate(folder, group, 'groups', Path(tree.__file__), 'quartet', 200,
                      ['--quartet-coverage', 'groups'])
    for k in ['.matrix.tsv', '.pairs.tsv', '.distances.tsv', '.quartets.tsv', '.excluded.tsv']:
        if main['output_sha256'][k] != result['run']['output_sha256'][k]:
            raise ValueError(f'unexpected difference in {k}')
    run(folder, 2000, 41, groups=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--group', choices=sorted(REFERENCES), required=True)
    p.add_argument('folders', nargs='+', type=Path)
    args = p.parse_args()
    for folder in args.folders:
        extra(folder, args.group)

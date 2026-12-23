"""Store only the stage information needed to replay ancestral and relay decisions."""
from pathlib import Path
from shutil import copyfile
import sys

STAGE = [
    'groups.tsv', 'coordinates.tsv', 'return/tracks.tsv', 'return/audit.tsv',
    'calls.tsv', 'candidates.tsv', 'audit.tsv', 'forward/audit.tsv',
]


def snapshot(src, dest):
    dest.mkdir(parents=True, exist_ok=True)
    files = ['templates.tsv', 'bridges.tsv', 'groups.tsv', 'truth.tsv', 'inputs.sha256', 'multi/calls.tsv']
    for n in (1, 2):
        files.extend(f'multi/stage{n}/{name}' for name in STAGE)
    for name in files:
        target = dest/name
        target.parent.mkdir(parents=True, exist_ok=True)
        copyfile(src/name, target)


if __name__ == '__main__':
    snapshot(*map(Path, sys.argv[1:]))

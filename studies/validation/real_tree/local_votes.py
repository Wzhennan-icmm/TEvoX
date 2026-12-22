#!/usr/bin/env python3
"""Post hoc check of individual local ballots, independent of whole-tree scoring."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np

from run_panel import sha
from score import Newick, restricted

LABELS = ('AB|CD', 'AC|BD', 'AD|BC')
PATTERNS = {'1100': 0, '0011': 0, '1010': 1, '0101': 1, '1001': 2, '0110': 2}


def write_local_votes(folder, dest):
    matrix = folder / 'quartet.matrix.tsv'
    votes = folder / 'quartet.quartets.tsv'
    record = json.loads((folder / 'quartet.score.json').read_text())
    expected = record['run']['output_sha256']
    if sha(matrix) != expected['.matrix.tsv'] or sha(votes) != expected['.quartets.tsv']:
        raise ValueError('mismatched matrix or quartet table')
    minimum = record['run']['options']['min_quartet_votes']
    with matrix.open() as f:
        rows = csv.reader(f, delimiter='\t')
        names = next(rows)[1:]
        patterns = Counter(''.join(row[1:]) for row in rows)
    n = sum(patterns.values())
    if n != record['run']['matrix_loci']:
        raise ValueError('unexpected locus count')
    # A common set of full-matrix resamples preserves dependencies among ballots.
    freq = np.array(list(patterns.values()))
    draws = np.random.default_rng(41).multinomial(n, freq / n, size=2000)
    reference = Newick(record['reference_newick']).parse()
    with votes.open() as src, dest.open('w') as out:
        table = csv.DictReader(src, delimiter='\t')
        writer = csv.DictWriter(out, fieldnames=table.fieldnames + [
            'local_bootstrap_pct', 'reference', 'local_agreement'], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in table:
            tips = [row[key] for key in 'abcd']
            idx = [names.index(g) for g in tips]
            bins = np.array([PATTERNS.get(''.join(p[i] for i in idx), -1) for p in patterns])
            counts = [int(freq[bins == i].sum()) for i in range(3)]
            if counts != [int(row[key]) for key in ('ab_cd', 'ac_bd', 'ad_bc')]:
                raise ValueError('local vote count mismatch')
            winner = (LABELS[counts.index(max(counts))]
                      if max(counts) >= minimum and counts.count(max(counts)) == 1 else '.')
            if winner != row['winner']:
                raise ValueError('unexpected local winner')
            pct = '.'
            if winner != '.':
                win = LABELS.index(winner)
                boot = [draws[:, bins == i].sum(axis=1) for i in range(3)]
                hits = boot[win] >= minimum
                for i in range(3):
                    if i != win:
                        hits &= boot[win] > boot[i]
                pct = f'{100 * hits.mean():.2f}'
            # Compare only after the local counts and resampling are complete.
            side, = restricted(reference.groups, set(tips))
            truth = next(LABELS[i] for i, g in enumerate(tips[1:])
                         if (tips[0] in side) == (g in side))
            writer.writerow(dict(row, local_bootstrap_pct=pct, reference=truth,
                                 local_agreement='NO_CALL' if winner == '.' else
                                 'MATCH' if winner == truth else 'CONFLICT'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='comparison directory with the quartet matrix')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    write_local_votes(args.folder, args.output)

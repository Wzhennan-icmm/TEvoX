#!/usr/bin/env python3
"""Check the replay's paired inputs, independent fits and scores. Print a TSV."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys


def summarize(folder, out):
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow('stage method matrix_loci informative compatible optima correct extra '
                    'missing rf quartets_correct quartets_conflicting retained_newick'.split())
    for mode in ('strict', 'plus'):
        for panel in ('previous', 'fragment', 'raw', 'merged'):
            stage = panel+'-'+mode
            root = folder/stage
            data = json.loads((root/'replicate.json').read_text())
            digest = hashlib.sha256((root/'insertion.matrix.tsv').read_bytes()).hexdigest()
            for method in ('compatibility', 'insertion'):
                tree = json.loads((root/(method+'.tree.json')).read_text())
                score = json.loads((root/(method+'.score.json')).read_text())
                topo = (root/(method+'.tree.nwk')).read_bytes()
                if (tree['output_sha256']['.matrix.tsv'] != digest or
                        hashlib.sha256(topo).hexdigest() != score['tree_sha256']):
                    raise ValueError(f'inconsistent tree or matrix at {stage}/{method}')
                fit = tree['compatibility']
                stats = [fit[k] for k in ('informative_loci', 'compatible_loci', 'optimal_trees')]
                if method == 'insertion':
                    if stats != [data[k] for k in ('informative', 'compatible', 'optima')]:
                        raise ValueError(f'independent fits disagree at {stage}')
                    with (root/'insertion.splits.tsv').open() as f:
                        edges = {r['side_a']: int(r['min_unique_loci'])
                                 for r in csv.DictReader(f, delimiter='\t')}
                    if edges != {k: v['min_unique'] for k, v in data['splits'].items()}:
                        raise ValueError(f'independent splits disagree at {stage}')
                writer.writerow((stage, method, tree['matrix_loci'], *stats,
                                 score['true_positive'], score['false_positive'],
                                 score['false_negative'], score['rf_distance'],
                                 score['quartets']['matched'], score['quartets']['conflicting'],
                                 topo.decode().strip()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='compare directory of replay.sh')
    summarize(parser.parse_args().folder, sys.stdout)

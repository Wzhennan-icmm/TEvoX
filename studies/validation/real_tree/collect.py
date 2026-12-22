#!/usr/bin/env python3
"""Validate, summarize and archive the three configurations on each comparison panel."""
import argparse
import csv
import json
from pathlib import Path
from shutil import copyfile

from compare import REFERENCES, OUTGROUP
from run_panel import sha
from score import score


METHODS = ('jaccard', 'quartet', 'groups')


def load(path):
    return json.loads(path.read_text())


def check(folder, group):
    source = sha(folder / 'joint.states.tsv.gz')
    records = load(folder / 'panels.json')
    raw = sum(r['counts']['loci'] for r in records.values())
    matrices = []
    rows = []
    for method in METHODS:
        path = folder / method
        result = load(path.with_suffix('.score.json'))
        run = load(path.with_suffix('.tree.json'))
        if run != result['run'] or source != run['input_sha256']:
            raise ValueError(f'input mismatch for {path}')
        if raw != run['input_qc']['input_loci']:
            raise ValueError(f'lost or duplicated input loci in {path}')
        options = run['options']
        estimator = 'jaccard' if method == 'jaccard' else 'quartet'
        if ((options['outgroup'], options['seed'], options['bootstrap'], options['min_support'])
                != (OUTGROUP[group], 17, 200, 70) or options.get('method', 'jaccard') != estimator
                or (estimator == 'quartet' and options['min_quartet_votes'] != 3)
                or options.get('quartet_coverage', 'tips') != ('groups' if method == 'groups' else 'tips')
                or options['complete_only'] or options['annotated_only']
                or options['multicopy'] != 'exclude' or options['min_union'] != 1):
            raise ValueError(f'unexpected protocol for {path}')
        for suffix, expected in run['output_sha256'].items():
            if sha(path.with_suffix(suffix)) != expected:
                raise ValueError(f'output mismatch for {path}{suffix}')
        matrices.append(run['output_sha256']['.matrix.tsv'])
        tree = path.with_suffix('.tree.nwk')
        stats = (score(REFERENCES[group], tree.read_text().strip()) if tree.exists()
                 else score(REFERENCES[group], taxa=','.join(run['taxa'])))
        stats = json.loads(json.dumps(stats))  # Tuples are stored as arrays.
        if (any(result[k] != v for k, v in stats.items()) or stats['excluded_reference_taxa']
                or stats['predicted_splits'] != run['retained_splits']):
            raise ValueError(f'score or tip mismatch for {path}')
        q = stats['quartets']
        rows.append(dict(method=method, input_loci=raw, matrix_loci=run['matrix_loci'],
                         informative_loci=run['informative_loci'],
                         reference_splits=stats['reference_splits'], correct=stats['true_positive'],
                         extra=stats['false_positive'], missed=stats['false_negative'],
                         rf=stats['rf_distance'], matched_quartets=q['matched'],
                         conflicting_quartets=q['conflicting'], unresolved_quartets=q['unresolved'],
                         status=run['status'], tree=stats['predicted_newick']))
    for name in ['sensitivity.json', 'groups.sensitivity.json']:
        matrices.append(load(folder / name)['matrix_sha256'])
    if len(set(matrices)) != 1:
        raise ValueError(f'inconsistent filtered matrices at {folder}')
    return rows


def collect(primates, flies, dest):
    dest.mkdir(parents=True, exist_ok=False)
    rows = []
    for label, start in [('odd', 1), ('even', 2)]:
        pooled = load(primates / label / 'panels.json')
        indices = list(range(start, 21, 2))
        if set(pooled) != {f'chr{i}' for i in indices}:
            raise ValueError('unexpected panels in ' + label)
        for i in indices:
            folder = primates / f'dev-{i}'
            chrom = f'chr{i}'
            if load(folder / 'panels.json') != {chrom: pooled[chrom]}:
                raise ValueError('different reconstructions for ' + chrom)
            for row in check(folder, 'primates'):
                rows.append(dict(partition=label, panel=chrom, **row))
    for label, folder, group in [('odd', primates / 'odd', 'primates'),
                                 ('even', primates / 'even', 'primates'),
                                 ('flies', flies, 'flies')]:
        for row in check(folder, group):
            rows.append(dict(partition=label, panel='pooled', **row))
        output = dest / label
        output.mkdir()
        for f in folder.iterdir():
            if f.suffix in ('.json', '.nwk', '.svg') or f.name.endswith(
                    ('.pairs.tsv', '.splits.tsv', '.quartets.tsv')):
                copyfile(f, output / f.name)
    with (dest / 'topologies.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    with (dest / 'regional_sensitivity.json').open('w') as f:
        json.dump({f'chr{i}': {k: load(primates / f'dev-{i}' / k)
                              for k in ('sensitivity.json', 'groups.sensitivity.json')}
                   for i in range(1, 21)}, f, indent=2, sort_keys=True)
        f.write('\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--primates', type=Path, required=True)
    ap.add_argument('--flies', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    collect(args.primates, args.flies, args.output)

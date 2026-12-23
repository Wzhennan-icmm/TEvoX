#!/usr/bin/env python3
"""Audit alpha.8 fly evidence after excluding DNAREP1_DM and TART_DV together."""
import argparse
from collections import Counter
import csv
from itertools import combinations, product
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

STUDY = Path(__file__).resolve().parents[1]
FAMILIES = STUDY / 'independent' / 'families.py'
TREE = STUDY.parents[1] / 'scripts' / 'tevox_tree.py'
SCORE = STUDY / 'real_tree' / 'score.py'
FOCUS = 'droEre1,droYak2'
REFERENCE = '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));'
ARMS = {
    'strict': ('baseline/evidence-strict.tsv', 'baseline/strict.json'),
    'plus': ('baseline/evidence-plus.tsv', 'baseline/plus.json'),
    'masked': ('controls/masked.tsv', 'controls/masked.json'),
    'quality': ('controls/quality.tsv', 'controls/quality.json'),
    'refined': ('refined/evidence.tsv', 'refined/families.json'),
    'combined': ('combined/evidence.tsv', 'combined/families.json'),
}


def run(script, *args):
    subprocess.run([sys.executable, '-B', script, *args], check=True)


def audit(evidence, original, out):
    out.mkdir()
    table = out/'evidence.tsv'
    shutil.copyfile(evidence, table)
    shutil.copyfile(original, out/'alpha8.json')
    # Verify the old single-family analysis before adding the second filter.
    with TemporaryDirectory(dir=out) as tmp:
        legacy = Path(tmp)/'old.json'
        run(FAMILIES, '--evidence', table, '--output', legacy)
        if legacy.read_bytes() != original.read_bytes():
            raise ValueError(f'alpha.8 single-family replay mismatch for {evidence}')
    old = json.loads(original.read_text())
    summary, matrix, states = out/'families.json', out/'filtered.tsv', out/'filtered.states.tsv'
    run(FAMILIES, '--evidence', table, '--output', summary, '--matrix', matrix, '--states', states,
        '--exclude-family', 'DNAREP1_DM', '--exclude-family', 'TART_DV')
    model = json.loads(summary.read_text())
    # This is the same full fit as alpha.8's leave-one-family-out analysis.
    expected = old['leave_one_family_out'].get('TART_DV', old['full_sample'])
    if any(expected[k] != v for k, v in model['full_sample'].items()):
        raise ValueError(f'leave-one-family-out fit disagrees for {evidence}')
    if any('TART' in label.upper() for labels in model['filtering']['labels'].values()
           for label in labels):
        raise ValueError('a further TART-labelled family was found in the archived input')
    run(TREE, '--states', states, '--method', 'insertion', '--outgroup', 'droAna2',
        '--bootstrap', '2000', '--seed', '41', '--output', out/'tree')
    if matrix.read_bytes() != (out/'tree.matrix.tsv').read_bytes():
        raise ValueError(f'tree input mismatch for {evidence}')
    run(SCORE, '--reference', REFERENCE, '--tree', out/'tree.tree.nwk', '--output', out/'score.json')
    score = json.loads((out/'score.json').read_text())
    return model, score, contrast(matrix, model, out/'focal.tsv')


def resolutions(taxa):
    """List rooted resolutions using sets, independently of the tree fitter."""
    if len(taxa) == 1:
        yield set()
        return
    pivot = min(taxa)
    for size in range(len(taxa)-1):
        for peers in combinations(sorted(taxa-{pivot}), size):
            left = frozenset(peers) | {pivot}
            right = taxa - left
            for a, b in product(resolutions(left), resolutions(right)):
                yield a | b | {left, right}


def contrast(matrix, model, output):
    """Group the fixed tree search by split to explain ties, never change its result."""
    with matrix.open() as f:
        rows = csv.DictReader(f, delimiter='\t')
        taxa = rows.fieldnames[1:]
        patterns = {row['locus_id']: ''.join(row[t] for t in taxa) for row in rows}
    if taxa != model['taxa'] or len(patterns) != model['full_sample']['informative_loci']:
        raise ValueError('input matrix and fitted model disagree')
    labels = {lid: name for name, ids in model['families'].items() for lid in ids}
    required = {lid: ({g for g, v in zip(taxa, pat) if v == '1'},
                      {g for g, v in zip(taxa, pat) if v == '0'})
                for lid, pat in patterns.items()}
    tips = frozenset(taxa)
    fits = []
    for tree in resolutions(tips):
        ids = {lid for lid, (yes, no) in required.items()
               if any(yes <= group and not no & group for group in tree)}
        fits.append((tree, ids))
    if len(fits) != model['full_sample']['total_trees']:
        raise ValueError('tree count mismatch')
    result = {}
    for key in model['stability']:
        side = frozenset(key.split(','))
        edge = {side, tips - side}
        winners = []
        for condition in (True, False):
            options = [ids for tree, ids in fits if bool(tree & edge) == condition]
            maximum = max(map(len, options))
            winners.append([ids for ids in options if len(ids) == maximum])
        yes, no = winners
        a, b = len(yes[0]), len(no[0])
        if (max(a, b) != model['full_sample']['compatible_loci'] or
                (a > b) != (key in model['full_sample']['branches']) or
                len(yes)*(a >= b) + len(no)*(b >= a) != model['full_sample']['optimal_trees']):
            raise ValueError(f'inconsistent split score for {key}')
        result[key] = (a, len(yes), b, len(no))
        if key == FOCUS:
            with output.open('x', newline='') as f:
                write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
                write(['locus_id','family',*taxa,'fit_with','trees_with','fit_without','trees_without'])
                for lid, pattern in patterns.items():
                    write([lid, labels[lid], *pattern, sum(lid in ids for ids in yes), len(yes),
                           sum(lid in ids for ids in no), len(no)])
    return result


def summarize(arm, model, score, contrasts, write):
    detail = model['full_sample']
    labels = model['filtering']
    stats = Counter({k: len(ids) for k, ids in labels['excluded'].items()})
    matched = {','.join(s) for s in score['matched_sides']}
    extras = score['conflicting_sides'] + score['compatible_extra_sides']
    predicted = matched | {','.join(s) for s in extras}
    for key, test in model['stability'].items():
        branch = detail['branches'].get(key, {})
        write([arm, labels['input_loci'], stats['DNAREP1_DM'], stats['TART_DV'],
               labels['included_loci'], len(model['families']), len(model['linkage']['blocks']),
               detail['optimal_trees'], key, int(key in detail['branches']),
               len(branch.get('unique_in_all', [])), len(branch.get('families_in_all', {})),
               *(model['bootstrap'][u]['common_support_pct'][key] for u in ('loci','blocks','families')),
               len(test['missing_after_deletion']), int(test['stable']),
               int(key in predicted), int(key in matched), *contrasts[key]])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--bundle', type=Path, help='alpha.8 TEvoX-validation directory')
    src.add_argument('--replay', type=Path, help='alpha.9 dual control directory')
    p.add_argument('--output', type=Path, required=True, help='new directory')
    args = p.parse_args()
    args.output.mkdir(parents=True)
    with (args.output/'results.tsv').open('x', newline='') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        write(['arm','input','dnarep1_excluded','tart_dv_excluded','included','families','blocks',
               'optima','split','in_consensus','common_unique','unique_families','loci_pct',
               'blocks_pct','families_pct','deletion_failures','stable','retained_tree','matched_tree',
               'score_with','optima_with','score_without','optima_without'])
        for name, (evidence, prior) in ARMS.items():
            if args.replay:
                paths = (args.replay/name/'evidence.tsv', args.replay/name/'alpha8.json')
            else:
                paths = (args.bundle/evidence, args.bundle/prior)
            summarize(name, *audit(*paths, args.output/name), write)


if __name__ == '__main__':
    main()

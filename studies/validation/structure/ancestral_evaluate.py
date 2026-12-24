"""Audit reconstruction sensitivity and compute held-out accuracy."""
from collections import defaultdict
from pathlib import Path
import sys

from ancestral_live import CASES, rows, st


def simulations(bundle, out, rates):
    stats = defaultdict(list)
    truth = {r['locus_id']: r['correct'] for r in rows(bundle/'correctness.tsv')}
    expected = {'%s.%02d.%02d' % (c, d, i) for c in CASES for d in rates for i in range(8)}
    if set(truth) != expected:
        raise ValueError('wrong simulation design')
    covered = defaultdict(set)
    for r in rows(out/'simulation'/'blocks.tsv'):
        if r['level'] == 'deep':
            covered[r['locus_id']].update(range(120+int(r['start_offset']), 120+int(r['end_offset'])))
    original = {r['locus_id']: r for r in rows(out/'simulation'/'sensitivity.tsv') if r['level'] == 'deep'}
    for r in rows(out/'simulation'/'summary.tsv'):
        if r['level'] != 'deep':
            continue
        key = r['locus_id']
        case, div, _ = key.split('.')
        mask = truth.pop(key)
        if (len(mask) != 240 or set(mask)-set('01.') or
                covered[key] != {i for i, x in enumerate(mask) if x != '.'} or
                len(covered[key]) != int(r['called_bp'])):
            raise ValueError('mask and replay disagree at '+key)
        if original[key]['called_bp'] != r['called_bp']:
            raise ValueError('changing edge rules affected base counts')
        numbers = [1, int(r['raw_groups']) >= 2, original[key]['decision'] == 'CONDITIONAL_SPAN',
                   r['decision'] == 'CONDITIONAL_SPAN',
                   int(r['called_bp']), mask.count('1')]
        for label in [div, 'all']:
            stats[(case, label)].append(numbers)
    if truth:
        raise ValueError('missing predictions')
    results = []
    for (case, div), data in sorted(stats.items()):
        n, raw, previous, accepted, calls, correct = map(sum, zip(*data))
        results.append([case, div, n, raw, previous, accepted, n*240, calls, correct, round(calls/(n*240), 6),
                        round(correct/calls, 6) if calls else 'NA'])
    st.write(out/'metrics.tsv', ('case divergence loci raw_spans geometry_spans spans attempted_bp called_bp '
                                 'correct_bp recovery accuracy').split(), results)


def score(bundle, out):
    simulations(bundle, out, (8, 16, 24))
    control = {}
    for r in rows(out/'marina'/'summary.tsv'):
        if r['level'] == 'deep':
            control[r.pop('locus_id')] = r
    if not control['MARINA'] == control['drop_targets'] == control['open_context']:
        raise ValueError('sensitive to long targets or prior')
    for r in rows(out/'marina'/'arms.tsv'):
        if r['role'] == 'masked' and r['usable_span'] != '0':
            raise ValueError('masked target contributes a span')


if __name__ == '__main__':
    score(*map(Path, sys.argv[1:]))

#!/usr/bin/env python3
"""Score B calls at synthetic A members, independently of the inference code."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path


KINDS = {'PRESENT_ANNOTATED': 'annotated', 'PRESENT_UNANNOTATED': 'unannotated',
         'EMPTY_SITE_CONFIRMED': 'empty'}
MASKS = {'UNKNOWN', 'UNCALLABLE', 'UNRESOLVED', 'ASSEMBLY_GAP', 'PROJECTION_AMBIGUOUS',
         'STRUCTURAL_ALTERNATIVE', 'FAMILY_OR_BOUNDARY_DISCORDANCE', '.', '?'}
TRUTH_KEYS = 'a_id b_id divergence case expected b_contig b_start b_end'
STATE_KEYS = 'locus_id genome_id state claimable member_ids contig start end'
TOLERANCE = 10


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, required):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required.split()) <= set(fields):
            raise ValueError(f'{path}: missing or duplicate fields')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'{path}:{reader.line_num}: malformed row')
            yield row


def interval(start, end, point_allowed=False):
    start, end = int(start), int(end)
    if start < 0 or end < start or (not point_allowed and end == start):
        raise ValueError(f'bad interval {start}-{end}')
    return start, end


def ground_truth(path):
    truth, seen_b = {}, set()
    for row in read(path, TRUTH_KEYS):
        aid, bid, expected = row['a_id'], row['b_id'], row['expected']
        if aid in truth or aid in ('', '.') or not row['case'] or not row['divergence']:
            raise ValueError(f'bad or duplicate truth member {aid!r}')
        if expected != 'UNKNOWN' and expected not in KINDS:
            raise ValueError(f'unknown expected state {expected}')
        if expected != 'UNKNOWN':
            if row['b_contig'] in ('', '.'):
                raise ValueError(f'{aid}: missing B truth coordinates')
            empty = KINDS[expected] == 'empty'
            a, b = interval(row['b_start'], row['b_end'], empty)
            if empty and a != b:
                raise ValueError(f'{aid}: true empty interval must be a point')
        if bid == '' or (bid != '.') != (KINDS.get(expected) == 'annotated') or bid in seen_b:
            raise ValueError(f'{aid}: invalid or duplicated B truth partner')
        if bid != '.':
            seen_b.add(bid)
        truth[aid] = row
    if not truth:
        raise ValueError('empty ground truth')
    return truth


def states_by_source(path, truth):
    # Locus labels have meaning only within the single supplied run.
    sources, targets, seen = {}, {}, set()
    for row in read(path, STATE_KEYS):
        locus, genome, state = row['locus_id'], row['genome_id'], row['state']
        if genome not in ('A', 'B') or locus in ('', '.') or (locus, genome) in seen:
            raise ValueError(f'unexpected or duplicate locus/genome row {locus}/{genome}')
        seen.add((locus, genome))
        claim = row['claimable'].lower()
        if claim not in ('true', 'false') or state not in KINDS and state not in MASKS:
            raise ValueError(f'bad claim or state at {locus}/{genome}')
        ids = [] if row['member_ids'] == '.' else row['member_ids'].split(',')
        if ((state == 'PRESENT_ANNOTATED') != bool(ids) or len(set(ids)) != len(ids)
                or any(i in ('', '.') for i in ids)
                or ('copy_count' in row and int(row['copy_count']) != len(ids))):
            raise ValueError(f'inconsistent member list at {locus}/{genome}')
        if genome == 'A':
            for aid in ids:
                if aid not in truth or aid in sources:
                    raise ValueError(f'unknown or repeated A member {aid}')
                sources[aid] = locus
        else:
            kind = KINDS.get(state) if claim == 'true' else None
            if kind in ('unannotated', 'empty'):
                if row['contig'] in ('', '.'):
                    raise ValueError(f'{locus}: no B projection')
                interval(row['start'], row['end'], kind == 'empty')
            targets[locus] = (kind, ids, row)
    return sources, targets


def located(t, row, kind):
    if row['contig'] != t['b_contig']:
        return False
    a, b = int(t['b_start']), int(t['b_end'])
    x, y = int(row['start']), int(row['end'])
    if kind == 'empty':
        # Both reported breakpoints must be close, not just their midpoint.
        return max(abs(x - a), abs(y - b)) <= TOLERANCE
    overlap = min(b, y) - max(a, x)
    return 10 * overlap >= 7 * max(b - a, y - x)


def evaluate(t, locus, target):
    wanted = KINDS.get(t['expected'])
    called, ids, row = target if target else (None, [], {})
    counts = Counter(n=1, missing_a=int(locus is None),
                     missing_b=int(locus is not None and target is None),
                     abstentions=int(called is None))
    if not wanted:
        counts['trap_n'] = 1
        if called:
            counts['trap_' + called] = 1
    else:
        counts[wanted + '_truth'] = 1
    if called:
        counts[called + '_called'] = len(ids) if called == 'annotated' else 1
        if called == 'annotated':
            correct = t['b_id'] in ids
            counts['wrong_links'] = len(ids) - int(correct)
            if counts['wrong_links'] and (wanted == 'annotated' or
                                          (wanted and t['b_contig'] not in row['contig'].split(','))):
                counts['wrong_copy'] = 1
        else:
            correct = called == wanted and located(t, row, called)
            if wanted and t['b_contig'] != row['contig']:
                counts['wrong_copy'] = 1
            elif called == wanted and not correct:
                counts['wrong_position'] = 1
        if correct:
            counts[called + '_tp'] = 1
    if ((wanted and not counts[wanted + '_tp']) or counts['wrong_links']
            or (not wanted and called) or not target):
        error = dict(a_id=t['a_id'], b_id=t['b_id'], case=t['case'], divergence=t['divergence'],
                     expected=t['expected'], predicted=row.get('state'), locus=locus,
                     called=called, predicted_b_ids=ids, wrong_copy=bool(counts['wrong_copy']),
                     wrong_position=bool(counts['wrong_position']),
                     truth_b=[t['b_contig'], t['b_start'], t['b_end']],
                     observed_b=[row.get(k) for k in ('contig', 'start', 'end')])
        return counts, error
    return counts, None


def metrics(tp, calls, truth):
    return dict(tp=tp, fp=calls - tp, fn=truth - tp, truth=truth, called=calls,
                precision=tp/calls if calls else None, recall=tp/truth if truth else None)


def summary(counts):
    keys = ('n', 'missing_a', 'missing_b', 'abstentions', 'wrong_copy',
            'wrong_links', 'wrong_position')
    out = {k: counts[k] for k in keys}
    out['traps'] = traps = {k: counts['trap_' + k] for k in KINDS.values()}
    traps['fp'] = sum(traps.values())
    traps['n'] = counts['trap_n']
    traps['rate'] = traps['fp']/traps['n'] if traps['n'] else None
    for k in KINDS.values():
        out[k] = metrics(counts[k + '_tp'], counts[k + '_called'], counts[k + '_truth'])
    out['all'] = metrics(*(sum(out[k][item] for k in KINDS.values())
                           for item in ('tp', 'called', 'truth')))
    return out


def score(truth_file, states_file):
    truth = ground_truth(truth_file)
    sources, targets = states_by_source(states_file, truth)
    overall = Counter()
    cases, rates = defaultdict(Counter), defaultdict(Counter)
    crossed = defaultdict(lambda: defaultdict(Counter))
    errors = []
    for aid, t in sorted(truth.items()):
        locus = sources.get(aid)
        counts, error = evaluate(t, locus, targets.get(locus))
        case, rate = t['case'], t['divergence']
        overall.update(counts)
        cases[case].update(counts)
        rates[rate].update(counts)
        crossed[rate][case].update(counts)
        if error:
            errors.append(error)
    return dict(overall=summary(overall),
                by_case={k: summary(v) for k, v in cases.items()},
                by_divergence={k: summary(v) for k, v in rates.items()},
                by_divergence_case={k: {c: summary(s) for c, s in v.items()}
                                    for k, v in crossed.items()},
                errors=errors, truth_sha256=digest(truth_file), states_sha256=digest(states_file),
                scorer_sha256=digest(Path(__file__)), empty_tolerance_bp=TOLERANCE,
                min_reciprocal_overlap=0.70)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--truth', required=True, type=Path)
    p.add_argument('--states', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    try:
        report = score(args.truth, args.states)
        with args.output.open('x') as out:
            json.dump(report, out, sort_keys=True, indent=2, allow_nan=False)
            out.write('\n')
    except (OSError, ValueError) as exc:
        p.error(str(exc))

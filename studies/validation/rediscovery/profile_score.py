"""Compare alpha.16, expanded exclusions and signed family competition on identical profiles."""
import csv
from collections import Counter
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
from tevox_relic import write
from tevox_ultrashort import decision, membership

PANELS = {'real': ('ultra/real', 293), 'trim': ('trim/joint', 80), 'recut': ('recut/search', 12)}
REVIEW = 'HOMOLOGY_REVIEW'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def index(rows, key='locus_id'):
    result = {r[key]: r for r in rows}
    if len(rows) != len(result):
        raise ValueError('duplicate ' + key)
    return result


def prepare(previous, renew, new, out):
    """Archive only hit metadata, never the sequence-bearing raw alignment columns."""
    old = out / 'baseline'
    old.mkdir(parents=True)
    for arm, (src, _) in PANELS.items():
        for d, dest in ((previous / src, old / arm), (new / arm, out / arm)):
            dest.mkdir()
            for name in ('features.tsv', 'summary.tsv'):
                shutil.copyfile(d / name, dest / name)
    for name in ('labels.tsv', 'types.tsv', 'details.tsv', 'long_hits.tsv'):
        shutil.copyfile(previous / 'trim' / name, old / name)
    labels = index(read(old / 'labels.tsv'))
    controls = [r for r in read(renew / 'fit/decisions.tsv') if r['locus_id'] in labels]
    fields = 'locus_id homology reference historical_match dm6 droSim1 droSec1 status'.split()
    write(old / 'controls.tsv', fields, ([r[k] for k in fields] for r in controls))
    # alpha.16 tabulated only the old winning subject(s). Look up any new ones
    # against the same original long-query hits, using origin/truncate.py's rule.
    tested = {(r['locus_id'], r['top']) for r in read(old / 'details.tsv')}
    extra = {(r['locus_id'], r['reference']) for r in read(out / 'trim/summary.tsv')} - tested
    hits = []
    with (renew / 'library.raw').open() as f:
        for line in f:
            q, ref, length, a, b, _, _, _, evalue, _ = line.split('\t', 9)
            k, species = q.split('.')
            if (k, ref) in extra:
                n = int(labels[k]['length'])
                start = (int(length) - n) // 2
                overlap = max(0, min(int(b), start + n) - max(int(a) - 1, start))
                hits.append((k, ref, species, int(b) - int(a) + 1, overlap, evalue))
    write(old / 'extra_hits.tsv', 'locus_id reference species span overlap evalue'.split(), sorted(hits))


def ungroup(r, members):
    """Use the same best score, vetoes and simulated maximum distribution as the new scan."""
    for key, blocked in (('reference', '0'), ('runner_ref', '0'), ('raw_runner_ref', '0'), ('veto_ref', '1')):
        if r[key] != '.' and members[r[key]]['excluded'] != blocked:
            raise ValueError('inconsistent exclusion for ' + r[key])
    if r['reference'] != '.':
        m = members[r['reference']]
        strand = '+' if m['strand'] == r['strand'] else '-'
        raw = r['raw_runner_ref']
        if (r['family'] != m['family'] or r['family_size'] != m['size'] or strand != r['family_strand']
                or (int(r['raw_runner_score']) != int(r['runner_score']) and (raw == r['reference'] or members[raw]['family'] != m['family']))):
            raise ValueError('inconsistent competition at ' + r['locus_id'])
    row = dict(r)
    for key in 'score veto_score runner_score raw_runner_score qs qe size aligned_groups ge draws n_loci'.split():
        row[key] = int(r[key])
    row['entropy'] = float(r['entropy'])
    ge, draws = row['ge'], row['draws']
    p = 8 / draws if ge == 8 else (ge + 1) / (draws + 1)
    adjusted = min(1, p * row['n_loci'])
    if decision(row, adjusted) != r['decision']:
        raise ValueError('inconsistent summary')
    return decision(dict(row, runner_score=row['raw_runner_score'], runner_ref=row['raw_runner_ref']), adjusted)


def score(out, mapping):
    old = out / 'baseline'
    members = membership(mapping, set())
    controls = index(read(old / 'controls.tsv'))
    labels = index(read(old / 'labels.tsv'))
    details = index([r for r in read(old / 'details.tsv') if r['mode'] == 'joint'])
    types = {r['reference']: r['label'] for r in read(old / 'types.tsv')}
    hits = {(r['locus_id'], r['reference'], r['species'])
            for name in ('long_hits.tsv', 'extra_hits.tsv') for r in read(old / name)
            if int(r['span']) >= 80 and int(r['overlap']) >= 16 and float(r['evalue']) <= 1e-10}

    def compare(k, ref):
        if k not in labels:
            return ['.'] * 5
        prior = labels[k]['prior']
        a, b = types[prior], types.get(ref, members[ref]['classification'])
        return [int(ref == prior), int(members[prior]['family'] == members[ref]['family']),
                int(a == b and '/' in a and not a.endswith('/.')),
                int(all((k, ref, s) in hits for s in ('yakuba', 'erecta'))), int(members[prior]['excluded'])]

    scores, summaries, changes = [], [], []
    keys = 'same_id same_family same_class longer prior_veto'.split()
    for arm, (_, n) in PANELS.items():
        before = index(read(old / arm / 'summary.tsv'))
        after = index(read(out / arm / 'summary.tsv'))
        if len(before) != n or before.keys() != after.keys():
            raise ValueError('mismatched panel ' + arm)
        if arm == 'trim' and not (labels.keys() == details.keys() == controls.keys() == before.keys()):
            raise ValueError('mismatched controls')
        tally, transitions = Counter(), Counter()
        for k, r in sorted(after.items()):
            o = before[k]
            if any(o[f] != r[f] for f in ('profile', 'n_loci', 'size', 'groups', 'audit')):
                raise ValueError('changed profile ' + k)
            mid = ungroup(r, members)
            prior = labels[k]['prior'] if arm == 'trim' else '.'
            old_stats, stats = (compare(k, v['reference']) if arm == 'trim' else ['.'] * len(keys) for v in (o, r))
            if arm == 'trim':
                d, ctrl = details[k], controls[k]
                if (ctrl['reference'] != prior or ctrl['historical_match'] != '0' or ctrl['homology'] != 'REVIEW'
                        or d['prior'] != prior or d['top'] != o['reference'] or d['decision'] != o['decision']
                        or labels[k]['length'] != d['length']
                        or [int(d[i]) for i in ('same_id', 'same_class', 'longer')] != [old_stats[i] for i in (0, 2, 3)]):
                    raise ValueError('inconsistent baseline at ' + k)
            scores.append([arm, k, r['size'], prior, o['reference'], r['reference'], r['family'],
                           int(o['reference'] != r['reference']), o['decision'], mid, r['decision'],
                           r['score'], r['raw_runner_score'], r['runner_score'], r['veto_score'], r['p_adjusted'],
                           *old_stats, *stats, controls[k]['status'] if arm == 'trim' else '.'])
            transitions[o['decision'], mid, r['decision']] += 1
            for stage, rule, metrics in (('alpha16', o['decision'], old_stats),
                                         ('raw', mid, stats), ('family', r['decision'], stats)):
                for cohort in (['all', 'review'] if rule == REVIEW else ['all']):
                    tally[stage, cohort, 'n'] += 1
                    if arm == 'trim':
                        for field, value in zip(keys, metrics):
                            tally[stage, cohort, field] += value
        changes.extend((arm, *calls, count) for calls, count in sorted(transitions.items()))
        for stage in ('alpha16', 'raw', 'family'):
            for cohort in ('all', 'review'):
                summaries.append([arm, stage, cohort, tally[stage, cohort, 'n'],
                                  *(tally[stage, cohort, field] if arm == 'trim' else '.' for field in keys)])
    write(out / 'comparison.tsv', 'panel locus_id size prior old_top top family changed_top alpha16 raw family_call '
          'score raw_runner_score runner_score veto_score p_adjusted'.split() + ['old_' + k for k in keys]
          + keys + ['prior_status'], scores)
    write(out / 'changes.tsv', 'panel alpha16 raw family_call count'.split(), changes)
    write(out / 'performance.tsv', ['panel', 'stage', 'cohort', 'n', *keys], summaries)


if __name__ == '__main__':
    {'prepare': prepare, 'score': score}[sys.argv[1]](*map(Path, sys.argv[2:]))

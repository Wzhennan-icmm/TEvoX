#!/usr/bin/env python3
"""MARINA sensitivity study. Compare a shared cut with nearby distinct TA targets."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
import tevox_breakpoint as bp

Y, E = 'droYak2', 'droEre1'
HOSTS = ('dm6', 'droSec1', 'droSim1')
RUNS = [(m, '.') for m in bp.MODELS] + [('base', t) for t in HOSTS]
FEATURES = ('model omitted pivot cut phase y_both_TA e_both_TA y_end_score e_end_score '
            'y_pm1 e_pm1 y_pm2 e_pm2').split()
KEY = 'model omitted pivot restriction'.split()


def read_grid(path):
    grids = defaultdict(lambda: defaultdict(dict))
    for r in bp.load(path / 'features.tsv', bp.FEATURES):
        run = r['model'], r['omitted']
        row = grids[run][int(r['cut'])]
        if r['carrier'] in row:
            raise ValueError('duplicate carrier')
        row[r['carrier']] = r
    if set(grids) != set(RUNS):
        raise ValueError('expected seven junction fits')
    for run, grid in grids.items():
        hosts = [t for t in HOSTS if t != run[1]]
        for cut, arm in grid.items():
            if (set(arm) != {Y, E} or any(arm[Y][k] != arm[E][k] for k in
                    ('target_TA', 'projected', 'pivot', 'report_cut')) or
                    arm[Y]['pivot'] != hosts[0]):
                raise ValueError('incomplete junction fit')
            for r in arm.values():
                r['pos'] = dict((t, int(x)) for t, x in
                                (pair.split(':') for pair in r['projected'].split(',')))
                if set(r['pos']) != set(hosts) or r['pos'][hosts[0]] != cut:
                    raise ValueError('invalid short projection')
                r['free'] = int(r['left_score']) + int(r['right_score'])
    return grids


def measure(path, junction, grids, out):
    samples = bp.windows(path, 200, 42)
    meta = {r['sample']: r for r in bp.load(junction / 'windows.tsv', bp.META)}
    if set(samples) != set(meta) or set(samples) != {*HOSTS, Y, E}:
        raise ValueError('unexpected samples')
    for t, w in samples.items():
        r = meta[t]
        if (w.strand != '+' or r['sha256'] != sha256(w.dna.encode()).hexdigest()
                or int(r['flank']) != 200 or int(r['radius']) != 42 or
                tuple(r[k] for k in bp.INPUT[:-1]) !=
                tuple(map(str, (*w[:6], w.coordinate(w.start), w.coordinate(w.end))))):
            raise ValueError('window differs from junction run')
    rows = []
    for model, omit in RUNS:
        hosts = [t for t in HOSTS if t != omit]
        weights = {t: 2 if model == 'balanced' and t == 'dm6' else 1 for t in hosts}
        fits = {(c, t): bp.profile(samples[c], samples[t], 200, 42, bp.MODELS[model])
                for c in (Y, E) for t in hosts}
        for cut, arm in sorted(grids[model, omit].items()):
            local = {t: x - samples[t].origin for t, x in arm[Y]['pos'].items()}
            phases = set.intersection(*(bp.ta(samples[t].dna, x) for t, x in local.items()))
            # Only the less truncated end of each carrier is fixed. Reuse the
            # opposite, unconstrained arm. Check the raw optimum against junction.
            scores, both = {}, {}
            for c, side in ((Y, 1), (E, 0)):
                w = samples[c]
                scores[c] = [sum(weights[t] * fits[c,t][x - samples[t].start + 42][side][j]
                                 for t, x in local.items()) for j in range(85)]
                if max(scores[c]) != int(arm[c][('left_score', 'right_score')[side]]):
                    raise ValueError('inconsistent junction scores')
                both[c] = {0, 1, 2}
                for col in ('starts', 'ends'):
                    slots = set()
                    for x in bp.indices(arm[c][col]):
                        slots.update(bp.ta(w.dna, x - w.origin))
                    both[c].intersection_update(slots)
            for k in sorted(phases):
                fixed = []
                for tolerance in (0, 1, 2):
                    for c, center, other in ((Y, 42 + 15 + k, 'left_score'),
                                             (E, 42 - 13 + k, 'right_score')):
                        local_peak = max(scores[c][center-tolerance:center+tolerance+1])
                        fixed.append(int(arm[c][other]) + local_peak)
                rows.append((model, omit, hosts[0], cut, k, int(k in both[Y]),
                             int(k in both[E]), *fixed))
    bp.write(out / 'targets.tsv', FEATURES, rows)


def score(grids, out):
    data = defaultdict(dict)
    for r in bp.load(out / 'targets.tsv', FEATURES):
        run, i, k = (r['model'], r['omitted']), int(r['cut']), int(r['phase'])
        v = grids[run][i]
        by, be, y, e, y1, e1, y2, e2 = (int(r[f]) for f in FEATURES[5:])
        if ((i, k) in data[run] or r['pivot'] != v[Y]['pivot'] or k not in range(3)
                or not y <= y1 <= y2 <= v[Y]['free'] or not e <= e1 <= e2 <= v[E]['free']
                or {by, be} - {0, 1}):
            raise ValueError('invalid target scores')
        data[run][i, k] = {'both': (by, be), 'ends': (y, e),
                           'ends_pm1': (y1, e1), 'ends_pm2': (y2, e2)}

    summary, winners, distances = [], [], []
    for run in RUNS:
        grid, opts = grids[run], data[run]
        for i, v in grid.items():
            slots = [a for (x, k), a in opts.items() if x == i]
            for n, c in enumerate((Y, E)):
                if (bool(slots) != bool(int(v[c]['target_TA'])) or
                        any(a['both'][n] for a in slots) != bool(int(v[c]['both_TA']))):
                    raise ValueError('phase masks conflict with junction')
        for restriction in ('free', 'center', 'ends', 'ends_pm1', 'ends_pm2'):
            key = (*run, next(iter(grid.values()))[Y]['pivot'], restriction)
            pairs = defaultdict(list)
            for (i, k), (j, l) in product(opts, repeat=2):
                if restriction == 'center' and (k != 1 or l != 1):
                    continue
                y, e = grid[i][Y], grid[j][E]
                delta = [e['pos'][t] - l - (x - k) for t, x in y['pos'].items()]
                if all(d == 0 for d in delta):
                    groups = ['shared_target']
                    if k == l:
                        groups.append('shared_cut')
                elif i != j and all(abs(d) >= 2 and (j-i)*d > 0 for d in delta):
                    groups = ['distinct']
                else:
                    continue
                if restriction.startswith('ends'):
                    a, b = opts[i,k][restriction][0], opts[j,l][restriction][1]
                else:
                    a, b = y['free'], e['free']
                row = (a+b, i-k, j-l, i, j, k, l, a, b, y['report_cut'], e['report_cut'])
                for g in groups:
                    pairs[g].append(row)
            if set(pairs) != {'shared_target', 'shared_cut', 'distinct'}:
                raise ValueError('insufficient alternatives for MARINA comparison')
            best = {g: max(x[0] for x in rows) for g, rows in pairs.items()}
            for g, rows in sorted(pairs.items()):
                winners.extend((*key, g, *x) for x in sorted(rows) if x[0] == best[g])
            a, b, c = (best[g] for g in ('shared_cut', 'shared_target', 'distinct'))
            summary.append((*key, a, b, c, c-a, c-b, len(pairs['shared_cut']),
                            len(pairs['shared_target']), len(pairs['distinct'])))
            by_span = defaultdict(list)
            for x in pairs['distinct']:
                by_span[abs(x[1]-x[2])].append(x)
            for d, rows in sorted(by_span.items()):
                peak = max(x[0] for x in rows)
                distances.append((*key, d, peak, peak-a, len(rows)))
    bp.write(out / 'summary.tsv', KEY + ('shared_cut shared_target distinct vs_cut vs_target '
             'n_shared_cut n_shared_target n_distinct').split(), summary)
    bp.write(out / 'winners.tsv', KEY + ('hypothesis score y_target e_target y_cut e_cut '
             'y_phase e_phase y_score e_score y_dm6_cut e_dm6_cut').split(), winners)
    bp.write(out / 'distance.tsv', KEY + 'target_distance score vs_cut n_pairs'.split(), distances)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--junction', required=True, type=Path, help='junction/marina directory')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--windows', type=Path, help='original junction/input.tsv')
    mode.add_argument('--replay', type=Path, help='directory containing targets.tsv')
    parser.add_argument('--output', required=True, type=Path, help='new directory')
    args = parser.parse_args()
    source = read_grid(args.junction)
    args.output.mkdir(parents=True)
    if args.windows:
        measure(args.windows, args.junction, source, args.output)
    else:
        shutil.copyfile(args.replay / 'targets.tsv', args.output / 'targets.tsv')
    score(source, args.output)

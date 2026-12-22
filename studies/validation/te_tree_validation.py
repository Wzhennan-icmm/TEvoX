#!/usr/bin/env python3
"""Seeded single-gain TE simulations and unrooted split recovery."""
import argparse
import csv
import hashlib
import json
import random
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


SEEDS = (83, 137, 251)
SIZES = (4, 6, 8)
SCENARIOS = ('clean', 'noisy', 'uninformative')
ENCODING = {1: ('PRESENT_ANNOTATED', 'true', 1),
            0: ('EMPTY_SITE_CONFIRMED', 'true', 0),
            None: ('UNRESOLVED', 'false', 0)}
BOOTSTRAP, BOOTSTRAP_SEED = 50, 17


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True,
                               indent=2, allow_nan=False) + '\n')


def bipartition(left, tips):
    """Canonicalize complementary sides and ignore terminal branches."""
    right = tips - left
    if min(len(left), len(right)) < 2:
        return None
    return min((tuple(sorted(left)), tuple(sorted(right))),
               key=lambda side: (len(side), side))


def design(n, seed):
    # Randomly coalesce ingroup lineages. Descendant sets record the result
    # of one insertion on each branch, before any observation noise.
    rng = random.Random(f'tree/{n}/{seed}')
    names = [f'S{i+1}' for i in range(n)]
    rng.shuffle(names)
    outgroup = names[0]
    branches = [(name, {name}) for name in names]
    active = branches[1:]
    while len(active) > 1:
        (a, x), (b, y) = (active.pop(rng.randrange(len(active))) for _ in range(2))
        joined = (f'({a},{b})', x | y)
        branches.append(joined)
        active.append(joined)
    tree = f'({outgroup},{active[0][0]});'
    tips = set(names)
    truth = {bipartition(group, tips) for _, group in branches} - {None}
    if len(truth) != n - 3:
        raise ValueError('invalid binary truth')
    events = []
    for _, descendants in branches:
        events.extend([descendants] * rng.randint(24, 36))
    return sorted(names), outgroup, tree, truth, events


def generate(root):
    cases = {}
    for n in SIZES:
        for seed in SEEDS:
            names, outgroup, tree, truth, events = design(n, seed)
            for scenario in SCENARIOS:
                case = f'n{n}_s{seed}_{scenario}'
                folder = root / case
                folder.mkdir(parents=True)
                path = folder / 'input.states.tsv'
                rng = random.Random(f'noise/{n}/{seed}')
                missing = flips = informative = 0
                records = []
                for group in events:
                    # For the negative control only terminal gains are observed.
                    if scenario == 'uninformative' and len(group) != 1:
                        continue
                    values = []
                    for name in names:
                        value = int(name in group)
                        if scenario == 'noisy':
                            if rng.random() < .15:
                                value = None
                                missing += 1
                            elif rng.random() < .04:
                                value = 1 - value
                                flips += 1
                        values.append(value)
                    informative += min(values.count(1), values.count(0)) >= 2
                    records.append(values)
                order = random.Random(f'order/{n}/{seed}/{scenario}')
                order.shuffle(records)
                rows = [(f'L{i:05d}', name, *ENCODING[value])
                        for i, values in enumerate(records, 1)
                        for name, value in zip(names, values)]
                order.shuffle(rows)
                with path.open('w', newline='') as stream:
                    writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
                    writer.writerow(['locus_id', 'genome_id', 'state', 'claimable', 'copy_count'])
                    writer.writerows(rows)
                cases[case] = dict(taxa=names, simulation_seed=seed, scenario=scenario,
                                   truth_newick=tree, outgroup=outgroup,
                                   truth_splits=sorted(truth), loci=len(records),
                                   informative_loci=informative, missing=missing, flips=flips,
                                   states_sha256=sha(path))
    save(root / 'inputs.json', cases)
    return cases


def read_splits(path, tips):
    retained = set()
    with path.open(newline='') as stream:
        table = csv.DictReader(stream, delimiter='\t')
        if not {'side_a', 'side_b', 'retained'} <= set(table.fieldnames or []):
            raise ValueError(f'invalid splits header: {path}')
        for row in table:
            sides = [row[s].split(',') for s in ('side_a', 'side_b')]
            left, right = map(set, sides)
            if (left | right != tips or left & right or
                    sum(map(len, sides)) != len(tips) or not left or not right):
                raise ValueError(f'bad taxon partition: {path}')
            if row['retained'] not in ('true', 'false'):
                raise ValueError(f'invalid retained flag: {path}')
            key = bipartition(left, tips)
            if row['retained'] == 'true' and key is not None:
                retained.add(key)
    return retained


def score(predicted, truth, control):
    # Even a fortuitous match in the no-signal control is unsupported.
    expected = set() if control else truth
    matched = predicted & expected
    return dict(expected=len(expected), retained=len(predicted), correct=len(matched),
                missed=len(expected - predicted), false_positive=len(predicted - expected),
                recovery=len(matched) / len(expected) if expected else None,
                precision=len(matched) / len(predicted) if predicted else None,
                recovered_splits=sorted(matched), missed_splits=sorted(expected - predicted),
                unexpected_splits=sorted(predicted - expected))


def validate(root, tool, cases):
    source_sha = sha(tool)
    module = tool.with_name("tevox_nj.py")
    module_sha = sha(module)
    runs = {}
    groups = defaultdict(list)
    for name, info in cases.items():
        folder = root / name
        states = folder / 'input.states.tsv'
        truth = set(info['truth_splits'])
        for mode in ('unrooted', 'outgroup'):
            cmd = [sys.executable, str(tool), '--states', states.name, '--output', mode,
                   '--bootstrap', str(BOOTSTRAP), '--seed', str(BOOTSTRAP_SEED)]
            if mode == 'outgroup':
                cmd += ['--outgroup', info['outgroup']]
            with (folder / (mode + '.log')).open('w') as log:
                subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
            if sha(states) != info['states_sha256']:
                raise ValueError(f'input changed during validation: {states}')
            splits = folder / (mode + '.splits.tsv')
            predicted = read_splits(splits, set(info['taxa']))
            metrics = score(predicted, truth, info['scenario'] == 'uninformative')
            groups[info['scenario'], mode].append(metrics)
            runs[name + '/' + mode] = dict(metrics=metrics, command=cmd, splits_sha256=sha(splits))
    if sha(tool) != source_sha or sha(module) != module_sha:
        raise ValueError('tree inference script changed during evaluation')
    summary = {}
    for (scenario, mode), metrics in groups.items():
        counts = {field: sum(m[field] for m in metrics)
                  for field in ('expected', 'retained', 'correct', 'missed', 'false_positive')}
        counts['recovery'] = counts['correct'] / counts['expected'] if counts['expected'] else None
        counts['precision'] = counts['correct'] / counts['retained'] if counts['retained'] else None
        counts['cases'] = len(metrics)
        counts['unresolved_cases'] = sum(not m['retained'] for m in metrics)
        summary[scenario + '/' + mode] = counts
    report = dict(scope='CONTROLLED_SINGLE_GAIN_SIMULATION_ONLY',
                  bootstrap=BOOTSTRAP, bootstrap_seed=BOOTSTRAP_SEED, tool_sha256=source_sha,
                  nj_sha256=module_sha, validation_sha256=sha(Path(__file__)),
                  inputs_sha256=sha(root / 'inputs.json'),
                  summary=summary, inputs=cases, runs=runs)
    save(root / 'summary.json', report)
    print(json.dumps(summary, indent=2, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tool', type=Path,
                        default=Path(__file__).resolve().parents[2] / 'scripts' / 'tevox_tree.py')
    parser.add_argument('--output', type=Path, required=True, help='new directory')
    parser.add_argument('--generate-only', action='store_true')
    args = parser.parse_args()
    if not args.generate_only and not args.tool.is_file():
        parser.error('provide the tree CLI path with --tool')
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    cases = generate(root)
    if not args.generate_only:
        validate(root, args.tool.resolve(), cases)


if __name__ == '__main__':
    main()

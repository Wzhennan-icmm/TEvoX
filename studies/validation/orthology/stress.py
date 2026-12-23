#!/usr/bin/env python3
"""Replay insertion compatibility on the 112 matrices of the four-method study."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory


PREVIOUS = Path(__file__).resolve().parents[1] / 'distant'
# Frozen inputs, truths, per-case splits and summary in the alpha.6 replay.
ALPHA6 = 'e4aa4923327c745e698c6d8ab54dc14c7fc195ee6b50be25439ae849e3dbcd71'
METHOD = 'insertion'


def load(path):
    spec = importlib.util.spec_from_file_location(path.parent.name + '_stress', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def replay():
    previous = load(PREVIOUS / 'stress.py')
    original = load(previous.ARCHIVE / 'stress.py')
    # This verifies the archived first three methods and re-runs the fourth.
    report = previous.replay()
    keys = ('cases', 'summary', 'cli_flags', 'methods', 'sizes', 'replicates')
    frozen = json.dumps({k: report[k] for k in keys}, sort_keys=True, separators=(',', ':'))
    published = json.loads((PREVIOUS / 'results.json').read_text())['stress']
    if hashlib.sha256(frozen.encode()).hexdigest() != ALPHA6 or published != report['summary']:
        raise ValueError('four-method replay differs from the frozen comparison')
    report.update(alpha6_sha256=ALPHA6, previous_replay_sha256=report['replay_sha256'],
                  replay_sha256=original.sha(Path(__file__)), replayed_method=METHOD,
                  verified_methods=list(report['methods']))
    original.METHODS[METHOD] = report['methods'][METHOD] = ['--method', METHOD]
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, digest in report['source_sha256'].items():
            target = root / name
            target.write_bytes((original.SCRIPTS / name).read_bytes())
            if original.sha(target) != digest:
                raise ValueError(f'{name} changed during replay')
        for key, case in report['cases'].items():
            scenario, n, rep = key.split('/')
            with TemporaryDirectory(dir=root) as work:
                states = Path(work) / 'states.tsv'
                taxa, truth, loci = original.simulate(states, int(n[1:]), int(rep[1:]), scenario)
                digest = original.sha(states)
                if (digest, loci, sorted(truth)) != (case['input_sha256'], case['loci'], case['truth']):
                    raise ValueError(f'{key} changed during replay')
                calls = original.run_cli(root / 'tevox_tree.py', states, METHOD, taxa, digest, loci)
            case[METHOD] = sorted(calls)
            extra = calls - truth
            counts = report['summary'][scenario].setdefault(METHOD, Counter())
            counts.update(cases=1, expected=len(truth), correct=len(calls & truth),
                          missed=len(truth - calls), false_positive=len(extra),
                          false_positive_cases=int(bool(extra)), conflicting=len(extra) if truth else 0,
                          null_false_splits=0 if truth else len(extra),
                          null_false_cases=int(not truth and bool(extra)), unresolved_cases=int(not calls))
            if counts['cases'] == len(report['sizes']) * report['replicates']:
                print(scenario, METHOD, dict(counts), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    output = p.parse_args().output
    if output.exists():
        p.error('use a fresh output file')
    result = replay()
    with output.open('x', encoding='utf-8') as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')

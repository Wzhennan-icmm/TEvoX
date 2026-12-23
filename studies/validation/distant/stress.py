#!/usr/bin/env python3
"""Post hoc compatibility replay on the archived 4- and 6-tip stress matrices."""
import argparse
from collections import Counter
import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory


ARCHIVE = Path(__file__).resolve().parents[1] / 'real_tree'
FROZEN_SHA256 = 'ed4def540fa294bbac726f5679870ee8cc820f81e4bf5e46012d4381ea58e125'
METHOD = 'compatibility'
SIZES = (4, 6)


def replay():
    # Load the original generator and its validated CLI runner in isolation.
    generator = ARCHIVE / 'stress.py'
    spec = importlib.util.spec_from_file_location('original_stress', generator)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    reference = ARCHIVE / 'stress.json'
    if original.sha(reference) != FROZEN_SHA256:
        raise ValueError('frozen three-method comparison changed')
    old = json.loads(reference.read_text())
    original.verify_baseline(old)
    if (old['cli_flags'] != original.FLAGS or old['methods'] != original.METHODS
            or old['replicates'] != original.REPLICATES):
        raise ValueError('incompatible experimental settings')
    original.METHODS = dict(original.METHODS, compatibility=['--method', METHOD])
    results = dict(scope='POST_HOC_SYNTHETIC_STRESS', seen_during_development=True,
                   baseline_sha256=FROZEN_SHA256, generator_sha256=original.sha(generator),
                   replay_sha256=original.sha(Path(__file__)), sizes=SIZES,
                   replicates=original.REPLICATES, cli_flags=original.FLAGS,
                   methods=original.METHODS, archived_methods=list(old['methods']),
                   replayed_method=METHOD, source_sha256={}, cases={}, summary={})
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name in ('tevox_tree.py', 'tevox_nj.py', 'tevox_quartets.py', 'tevox_compatibility.py'):
            target = root / name
            target.write_bytes((original.SCRIPTS / name).read_bytes())
            results['source_sha256'][name] = original.sha(target)
        for scenario in original.SCENARIOS:
            totals = {name: Counter() for name in original.METHODS}
            for n in SIZES:
                for rep in range(original.REPLICATES):
                    key = f'{scenario}/n{n}/r{rep}'
                    case = dict(old['cases'][key])
                    with TemporaryDirectory(dir=root) as work:
                        states = Path(work) / 'states.tsv'
                        names, truth, loci = original.simulate(states, n, rep, scenario)
                        digest = original.sha(states)
                        if (case['input_sha256'] != digest or case['loci'] != loci
                                or case['truth'] != sorted(truth)):
                            raise ValueError(f'{key}: states or truth differ from archive')
                        inferred = original.run_cli(root / 'tevox_tree.py', states, METHOD,
                                                    names, digest, loci)
                        case[METHOD] = sorted(inferred)
                    results['cases'][key] = case
                    for name, counts in totals.items():
                        estimate = set(case[name])
                        extra = estimate - truth
                        # With fully binary truth any extra split conflicts.
                        # In the null controls any resolution is a false call.
                        counts.update(cases=1, expected=len(truth), correct=len(estimate & truth),
                                      missed=len(truth - estimate), false_positive=len(extra),
                                      false_positive_cases=int(bool(extra)),
                                      conflicting=len(extra) if truth else 0,
                                      null_false_splits=len(extra) if not truth else 0,
                                      null_false_cases=int(not truth and bool(extra)),
                                      unresolved_cases=int(not estimate))
            results['summary'][scenario] = totals
            print(scenario, dict(totals[METHOD]), flush=True)
    return results


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True, type=Path, help='new comparison JSON file')
    output = p.parse_args().output
    if output.exists():
        p.error('use a fresh output file')
    report = replay()
    with output.open('x', encoding='utf-8') as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')

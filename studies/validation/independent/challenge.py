#!/usr/bin/env python3
"""Frozen synthetic windows and scoring for distant TE empty-junction refinement."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import random
import re


PARTITIONS = {'dev': (5317781, 5), 'holdout': (94026017, 15)}
RATES = (18, 26, 33)
EMPTY = ('empty', 'indels', 'tsd', 'drift', 'drift_tsd', 'mosaic')
UNSAFE = ('fragment', 'replacement', 'retained', 'duplication', 'gap',
          'inversion', 'truncation', 'lost_core')
CASES = ('case_id', 'source', 'te_start', 'te_end', 'target',
         'predicted', 'left_cut', 'right_cut')
TRUTH = ('case_id', 'scenario', 'divergence', 'truth', 'lo', 'hi')
PREDICTIONS = ('case_id', 'cut')
DNA = 'ACGT'
TOLERANCE = 10
LOCKS = {
    'dev': ('4840f1afcff67623420ec29c4e3d75a7084bfa6fa51d56a37af64db763f39fba',
            '461e0fe2dc89b93758f213a7c49b33587677fe722e7156a7167b9cf95551690a'),
    'holdout': ('4d71ecc2193c3a6dedd385fa0b4d17218197954664541d1b49745342f1fb09e7',
                '18a4d965dc47e1952cea195d032bbc1757e4ea68bb293b65559cb8df8290e17d'),
}


def reverse(seq):
    return seq.translate(str.maketrans(DNA, 'TGCA'))[::-1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, header, rows):
    with path.open('x', encoding='ascii', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


class Simulation:
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.gc = 0.42
        self.library = [self.sequence(n) for n in (76, 103, 142, 205, 299, 475)]

    def sequence(self, n):
        gc = self.gc
        return ''.join(self.rng.choices(DNA, weights=[1-gc, gc, gc, 1-gc], k=n))

    def diverge(self, sequence, rate, indels=False):
        # Substitutions and occasional independent short indel tracts.
        rng = self.rng
        changed = list(sequence)
        for pos in rng.sample(range(len(changed)), round(len(changed)*rate/100)):
            changed[pos] = rng.choice(DNA.replace(changed[pos], ''))
        if indels:
            for pos in sorted(rng.sample(range(8, len(changed)-8), rng.randint(6, 15)), reverse=True):
                size = rng.choice((1, 1, 1, 2, 2, 3, 4, 6))
                if rng.randrange(2):
                    changed[pos:pos] = self.sequence(size)
                else:
                    del changed[pos:pos+size]
        return ''.join(changed)

    def example(self, scenario, rate):
        rng = self.rng
        self.gc = rng.uniform(0.31, 0.56)
        te = self.diverge(rng.choice(self.library), rng.randrange(4, 19))
        if rng.randrange(2):
            te = reverse(te)
        tsd = self.sequence(rng.choice((2, 4, 5, 8, 9, 12))) if scenario in ('tsd', 'drift_tsd') else ''
        flank = 1000-len(tsd)
        a, b = self.sequence(flank), self.sequence(flank)
        source = a+tsd+te+tsd+b
        left = self.diverge(a, rate, scenario != 'empty')
        right = self.diverge(b, rate, scenario != 'empty')
        center = self.diverge(tsd, rate)
        flip = rng.randrange(2)
        if scenario == 'mosaic':
            # Conserved proximal sequence separated from the distal flank by unrelated DNA.
            n = rng.randint(79, 163)
            left = left[:-n-260] + self.sequence(260) + left[-n:]
            right = right[:n] + self.sequence(260) + right[n+260:]
        elif scenario == 'fragment':
            retained = rng.randint(14, min(len(te)//2, 72))
            center = self.diverge(te[-retained:] if flip else te[:retained], rate)
        elif scenario == 'replacement':
            center = self.sequence(rng.randint(18, 110))
        elif scenario == 'retained':
            center = self.diverge(te, rate, True)
        elif scenario == 'duplication':
            # Two indistinguishable proximal flank pairs at different cuts.
            n = rng.randint(86, 146)
            center = right[:n] + self.sequence(rng.randint(4, 24)) + left[-n:]
        elif scenario == 'gap':
            center = 'N'*rng.randint(3, 32)
        elif scenario == 'inversion':
            n = rng.randint(160, 460)
            if flip:
                left = left[:-n] + reverse(left[-n:])
            else:
                right = reverse(right[:n]) + right[n:]
        elif scenario == 'lost_core':
            n = rng.randint(112, 265)
            left = left[:-n] + self.sequence(n)
            right = self.sequence(n) + right[n:]

        # Vary the position of the target within a fixed window. This prevents
        # inferring either event size or truth from the window length alone.
        x = (2000-len(center))//2 + rng.randint(-103, 103)
        left = (self.sequence(200)+left)[-x:]
        right = (right+self.sequence(200))[:2000-x-len(center)]
        if scenario == 'truncation':
            n = rng.randint(4, 24)
            if flip:
                left = left[-n:]
            else:
                right = right[:n]
        target = left+center+right
        lo, hi = len(left), len(left)+len(center)
        # A target-site duplication straddles a single ancestral copy.
        lc, rc = (hi, lo) if tsd else (lo, hi)
        if scenario == 'duplication':
            lc = rc = lo if flip else hi
        # An error shared by both mapped anchors cannot be diagnosed by span alone.
        delta = rng.randint(-8, 8)
        if scenario in ('drift', 'drift_tsd'):
            delta = rng.choice((-1, 1))*rng.randint(25, 92)
        width = rng.choice((2, 4, 8, 16))
        def noisy(cut):
            return max(0, min(len(target), cut+delta+rng.randint(-width, width)))
        lc, rc = noisy(lc), noisy(rc)
        key = 'w%016x' % rng.getrandbits(64)
        case = (key, source, 1000, 1000+len(te), target, (lc+rc)//2, lc, rc)
        label = ('EMPTY', lo, hi) if scenario in EMPTY else ('ABSTAIN', '.', '.')
        return case, (key, scenario, rate, *label)


def generate(split, folder):
    seed, count = PARTITIONS[split]
    simulation = Simulation(seed)
    pairs = [simulation.example(s, rate) for s in EMPTY+UNSAFE
             for rate in RATES for _ in range(count)]
    simulation.rng.shuffle(pairs)
    if len({c[0] for c, t in pairs}) != len(pairs):
        raise ValueError('duplicate case')
    folder.mkdir(parents=True)
    table(folder/'cases.tsv', CASES, (c for c, t in pairs))
    table(folder/'truth.tsv', TRUTH, (t for c, t in pairs))
    manifest = dict(seed=seed, split=split, count=len(pairs), repeats=count,
                    cases_sha256=sha(folder/'cases.tsv'), truth_sha256=sha(folder/'truth.tsv'))
    verify(split, manifest)
    (folder/'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
    return manifest


def verify(split, manifest):
    if (manifest['cases_sha256'], manifest['truth_sha256']) != LOCKS[split]:
        raise ValueError('input differs from the frozen partition')


def rows(path, header):
    with path.open(encoding='ascii', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        if next(reader, None) != list(header):
            raise ValueError(f'{path} requires header {header}')
        records = {}
        for row in reader:
            if len(row) != len(header) or not row[0] or row[0] in records:
                raise ValueError(f'{path} line {reader.line_num}: wrong size or duplicate key')
            records[row[0]] = dict(zip(header, row))
    return records


def parse_cut(value, size):
    if value == '.':
        return None
    if re.fullmatch(r'[0-9]+', value) and int(value) <= size:
        return int(value)
    raise ValueError(f'cut {value!r} must be . or an integer from 0 to {size}')


def span_only(case):
    """Isolate the old residual-span rule. Do not emulate external chain evidence."""
    left, right = int(case['left_cut']), int(case['right_cut'])
    te_length = int(case['te_end'])-int(case['te_start'])
    if abs(right-left) <= min(12, te_length//10):
        return int(case['predicted'])
    return None


def delta(truth, cut):
    if truth['truth'] == 'ABSTAIN' or cut is None:
        return None
    return max(0, int(truth['lo'])-cut, cut-int(truth['hi']))


def ratio(a, b):
    return a/b if b else None


def statistics(entries):
    counts = Counter(n=0, positive=0, called=0, unsafe=0, false_empty=0, wrong_cut=0,
                     exact=0, tp=0)
    distances = []
    for truth, cut in entries:
        good = truth['truth'] == 'EMPTY'
        counts['n'] += 1
        counts['positive'] += good
        counts['unsafe'] += not good
        if cut is None:
            continue
        counts['called'] += 1
        if not good:
            counts['false_empty'] += 1
            continue
        error = delta(truth, cut)
        distances.append(error)
        counts['exact'] += error == 0
        counts['tp'] += error <= TOLERANCE
        counts['wrong_cut'] += error > TOLERANCE
    tp, called, positive = counts['tp'], counts['called'], counts['positive']
    distances.sort()
    def percentile(p):
        return distances[(len(distances)*p+99)//100-1] if distances else None
    return dict(**counts, fp=called-tp, fn=positive-tp,
                precision=ratio(tp, called), recall=ratio(tp, positive),
                f1=ratio(2*tp, called+positive),
                false_empty_rate=ratio(counts['false_empty'], counts['unsafe']),
                error_bp_p50=percentile(50), error_bp_p95=percentile(95))


def report(truth, calls):
    def select(field, value):
        return statistics((r, calls[k]) for k, r in truth.items() if r[field] == value)
    return dict(overall=statistics((r, calls[k]) for k, r in truth.items()),
                by_scenario={s: select('scenario', s) for s in EMPTY+UNSAFE},
                by_divergence={str(rate): select('divergence', str(rate)) for rate in RATES},
                errors=[dict(case_id=k, scenario=r['scenario'], truth=r['truth'], cut=calls[k],
                             error_bp=delta(r, calls[k])) for k, r in truth.items()
                        if (r['truth'] == 'EMPTY' and
                            (calls[k] is None or delta(r, calls[k]) > TOLERANCE))
                        or (r['truth'] == 'ABSTAIN' and calls[k] is not None)])


def score(data, predictions):
    split = json.loads((data/'manifest.json').read_text())['split']
    manifest = dict(split=split, cases_sha256=sha(data/'cases.tsv'), truth_sha256=sha(data/'truth.tsv'))
    verify(split, manifest)
    cases = rows(data/'cases.tsv', CASES)
    truth = rows(data/'truth.tsv', TRUTH)
    result = rows(predictions, PREDICTIONS)
    if not cases.keys() == truth.keys() == result.keys():
        raise ValueError('cases, truth and predictions must contain exactly the same IDs')
    predicted = {k: parse_cut(result[k]['cut'], len(r['target'])) for k, r in cases.items()}
    baseline = {k: span_only(r) for k, r in cases.items()}
    joint = {k: (cut if baseline[k] is not None else None) for k, cut in predicted.items()}
    return dict(**manifest, scorer_sha256=sha(Path(__file__)), predictions_sha256=sha(predictions),
                tolerance_bp=TOLERANCE, span_only=report(truth, baseline),
                predictions=report(truth, predicted), span_and_predictions=report(truth, joint))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    g = sub.add_parser('generate')
    g.add_argument('--split', choices=sorted(PARTITIONS), required=True)
    g.add_argument('--output', type=Path, required=True, help='fresh directory')
    p = sub.add_parser('score')
    p.add_argument('--data', type=Path, required=True, help='frozen directory')
    p.add_argument('--predictions', type=Path, required=True, help='columns case_id and cut, . to abstain')
    p.add_argument('--output', type=Path, required=True, help='fresh JSON file')
    args = parser.parse_args()
    try:
        if args.command == 'generate':
            print(generate(args.split, args.output))
        else:
            scores = score(args.data, args.predictions)
            with args.output.open('x', encoding='ascii') as stream:
                json.dump(scores, stream, indent=2, sort_keys=True, allow_nan=False)
                stream.write('\n')
            for key in ('span_only', 'predictions', 'span_and_predictions'):
                print(key, scores[key]['overall'])
    except (OSError, KeyError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

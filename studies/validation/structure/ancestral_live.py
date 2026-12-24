"""Build the archived structural panel from alpha.17 and alpha.19 outputs."""
import argparse
import csv
import hashlib
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_structural as st
from tevox_ultrashort import fasta

NEAR = dict(dm6=16087746, droSim1=15420866, droSec1=8180492)
LONG = {'droYak2', 'droEre1'}
CASES = ('intact', 'inserted', 'split', 'inverted', 'duplicated', 'mixed')


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def real(outer, previous):
    seq = dict(fasta(outer/'outer.fa'))
    meta = {r['target']: r for r in rows(outer/'outer.tsv')}
    context = {r['target']: r['decision'] for p in ('near', 'long', 'far')
               for r in rows(previous/'continuity'/p/'summary.tsv')}
    if set(meta) != set(seq) or set(meta) != set(context) or len(meta) != 14:
        raise ValueError('expected 14 shared samples')
    windows, anchors = [], []
    for name in ('MARINA', 'merge_clades', 'open_context', 'drop_targets', 'sim_pivot', 'sec_pivot'):
        pivot = {'sim_pivot': 'droSim1', 'sec_pivot': 'droSec1'}.get(name, 'dm6')
        for t, r in meta.items():
            if t in LONG and name == 'drop_targets':
                continue
            group = t
            if t in ('biarmipes', 'suzukii') or (name == 'merge_clades' and t == 'takahashii'):
                group = 'suzukii_group'
            if t in ('droSim1', 'droSec1'):
                group = 'simulans_group'
            role = ('pivot' if t == pivot else 'near' if t in NEAR else
                    'masked' if t in LONG else 'external')
            prior = 'PASS' if context[t] == 'LOCAL_REVIEW' else 'FAIL'
            center = NEAR[t]-int(r['a']) if t in NEAR else 3000
            if len(seq[t]) != 6000 or int(r['b'])-int(r['a']) != 6000:
                raise ValueError('expected oriented 6 kb windows')
            windows.append([name, t, group, role, r['contig'], r['a'], r['strand'], center,
                            'OPEN' if name == 'open_context' else prior, seq[t]])
        for r in rows(previous/'bridge'/'flanks.tsv'):
            side = {'left': 'left', 'in': 'right', 'out': 'outer'}[r['probe']]
            if r['check'] == 'RETURN':
                anchors.append([name, r['target'], side, r['contig'], r['start'], r['end'],
                                r['strand'], 'RETURN'])
        probes = {'dm6_1100': 'left', 'dm6_3410': 'right', 'dm6_6550': 'outer'}
        with (previous/'bridge'/'global.tsv').open() as f:
            for r in csv.reader(f, delimiter='\t'):
                if (r[0] in (set(NEAR) | LONG) and r[1] in probes and int(r[12]) >= 40 and
                        int(r[11]) >= 300 and (name != 'drop_targets' or r[0] not in LONG)):
                    anchors.append([name, r[0], probes[r[1]], r[6], r[8], r[9], r[5], 'MAP'])
    return windows, anchors


def simulate(seed=20260520, rates=(8, 16, 24)):
    rng = random.Random(seed)
    windows, anchors, truth = [], [], {}

    def dna(n):
        return ''.join(rng.choices('ACGT', weights=[3, 2, 2, 3], k=n))

    def mutate(s, rate):
        return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < rate else c for c in s)

    for rate in rates:
        for replicate in range(8):
            founder = dna(480)
            panel = [mutate(founder, p) for p in [.035, .035]+[rate/100]*4]
            # A technical replicate must not add a fourth outgroup lineage.
            panel[-1] = panel[-2]
            for case in CASES:
                key = '%s.%02d.%02d' % (case, rate, replicate)
                truth[key] = founder[120:360]
                for i, s in enumerate(panel):
                    group = 'group%d' % min(i, 4)
                    target = 'sample%d' % i
                    role = ['pivot', 'near'][i] if i < 2 else 'external'
                    strand = '-' if (i+replicate) % 2 else '+'
                    event = 'intact' if i < 2 else case
                    gap = 75 if event == 'inserted' else 0
                    s = s[:240]+dna(gap)+s[240:]
                    if event == 'duplicated':
                        s = s+dna(30)+s
                    windows.append([key, target, group, role, 'chr', 1200, strand, 240,
                                    'OPEN', s])
                    for side, a, b in [('left', 24, 180), ('right', 300+gap, 456+gap),
                                       ('outer', 1120, 1270)]:
                        t, direction = 'chr', strand
                        if event == 'split' and side == 'right':
                            t = 'other'
                        if event == 'inverted' and side == 'right':
                            direction = '+' if strand == '-' else '-'
                        if event == 'mixed' and side == ('left' if i == 3 else 'right'):
                            t = 'other'
                        if strand == '-':
                            a, b = len(s)-b, len(s)-a
                        anchors.append([key, target, side, t, 1200+a, 1200+b, direction, 'RETURN'])
    return windows, anchors, truth


def run(data, folder, radius):
    with TemporaryDirectory() as tmp:
        w, a = Path(tmp)/'w.tsv', Path(tmp)/'a.tsv'
        st.write(w, st.WINDOWS, data[0])
        st.write(a, st.ANCHORS, data[1])
        st.run(w, a, folder, radius)


def score(truth, path):
    predictions = {k: ['.']*240 for k in truth}
    for label, s in fasta(path/'blocks.fa'):
        key, level, interval = label.split('|')
        if level != 'deep':
            continue
        a, b = map(int, interval.split('..'))
        predictions[key][a+120:b+120] = s
    st.write(path.parent/'correctness.tsv', ['locus_id', 'correct'],
             ([k, ''.join('.' if c == '.' else str(int(c == t))
                          for c, t in zip(predictions[k], template))] for k, template in truth.items()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('outer', type=Path)
    p.add_argument('previous', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    dest = args.output
    dest.mkdir()
    paths = [args.outer/'outer.tsv', args.outer/'outer.fa', args.previous/'bridge'/'flanks.tsv',
             args.previous/'bridge'/'global.tsv'] + [
                 args.previous/'continuity'/t/'summary.tsv' for t in ('near', 'far', 'long')]
    st.write(dest/'sources.tsv', ['source', 'sha256'],
             ([('alpha17/'+p.name if p.parent == args.outer else
                'alpha19/'+str(p.relative_to(args.previous))), hashlib.sha256(p.read_bytes()).hexdigest()]
              for p in paths))
    run(real(args.outer, args.previous), dest/'marina', 900)
    panel = simulate()
    run(panel, dest/'simulation', 120)
    score(panel[2], dest/'simulation')
    (dest/'bundle').mkdir()
    for path in dest.glob('*.tsv'):
        shutil.copy(path, dest/'bundle')
    for name in ('marina', 'simulation'):
        (dest/'bundle'/name).mkdir()
        for path in (dest/name).glob('*.tsv'):
            shutil.copy(path, dest/'bundle'/name)

    subprocess.run([sys.executable, '-B', Path(__file__).with_name('ancestral_evaluate.py'),
                    dest/'bundle', dest/'bundle'], check=True)


if __name__ == '__main__':
    main()

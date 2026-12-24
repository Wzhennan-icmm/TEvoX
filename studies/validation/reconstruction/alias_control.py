"""Deterministic truth for exact primary-component boundaries and competitors."""
import csv
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


def complement(seq):
    return seq.translate(str.maketrans('ACGTRYMKSWBDHVN', 'TGCAYRKMSWVHDBN'))[::-1]


def generate():
    rng = random.Random(15250801)
    primary = {'A': '', 'B': ''}
    tests = {}
    truth = {}

    def dna(n=10240):
        return ''.join(rng.choices('ACGT', k=n))

    def add(component, chrom='A'):
        if primary[chrom]:
            primary[chrom] += 'N'*100
        start = len(primary[chrom])
        primary[chrom] += component
        return start

    def sample(case, seq, target, start=-1, strand='.'):
        name = case + '_' + str(k)
        tests[name] = seq
        truth[name] = (case, target, start, strand)

    for k in range(8):
        s, t = dna(), dna()
        sample('exact', s, 'ALIAS', add(s), '+')
        # Internal ambiguity remains literal and orientation-dependent.
        u = t[:300] + 'RYMKSWBDHVN'*5 + t[355:]
        sample('reverse', complement(u), 'ALIAS', add(u), '-')
        s = dna()
        add(s)
        sample('substitution', s[:500] + ('A' if s[500] != 'A' else 'C') + s[501:], 'NO_COMPONENT')
        sample('truncation', s[:-10], 'NO_COMPONENT')
        s = dna()
        add(s[:300]+'N'+s[301:])
        sample('N_mismatch', s, 'NO_COMPONENT')
        s = dna(9999)
        add(s)
        sample('short', s, 'SHORT')
        s = dna()
        add('GA'+s+'TC')
        sample('interior', s, 'NO_COMPONENT')
        s = dna()
        add(s)
        add(complement(s) if k%2 else s, 'A' if k%4 < 2 else 'B')
        sample('repeated_primary', s, 'MULTIPLE')
        s = dna()
        add(s)
        add('GT' + complement(s) + 'CT', 'B')
        sample('embedded_competitor', s, 'MULTIPLE')
        s = dna(5200)
        pal = s + complement(s)
        add(pal)
        sample('palindrome', pal, 'MULTIPLE')
        s = dna()
        add(s)
        sample('duplicate_1', s, 'OVERLAP')
        sample('duplicate_2', complement(s), 'OVERLAP')
        s, t = dna(), dna()
        add(s)
        add(t)
        sample('nested', s, 'OVERLAP')
        sample('spanning', s+'N'*100+t, 'OVERLAP')
        s = dna()
        add(s)
        sample('ambiguous_tip', 'N'+s[1:], 'AMBIGUOUS_BASES')
        s = dna(5000)+'N'*600+dna(5000)
        add(s)
        sample('gappy', s, 'AMBIGUOUS_BASES')
        s = dna(5)*2048
        add(s)
        sample('periodic', s, 'LOW_COMPLEXITY')
    return primary, tests, truth


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def run(out):
    primary, tests, truth = generate()
    out.mkdir()
    with TemporaryDirectory() as temp:
        d = Path(temp)
        (d/'p').write_text('A\nB\n')
        with (d/'ref.fa').open('w') as f:
            for name, seq in (*primary.items(), *tests.items()):
                f.write(f'>{name}\n{seq}\n')
        with (d/'probe.bed').open('w') as f:
            for key in truth:
                f.write(f'{key}\t11\t91\t{key}\t0\t+\n')
        subprocess.run([sys.executable, '-B', 'scripts/tevox_alias.py', '--fasta', d/'ref.fa',
                        '--chromosomes', d/'p', '--output', out/'audit', '--intervals', d/'probe.bed'],
                       check=True)
    audit = {r['contig']:r['decision'] for r in rows(out/'audit/audit.tsv')}
    intervals = {r[3]: r for r in (row.split('\t')
                 for row in (out/'audit/intervals.bed').read_text().splitlines())}
    with (out/'cases.tsv').open('w') as f:
        f.write('contig\tcase\texpected\tobserved\tsource\tstart\tend\tstrand\n')
        for name, (case, decision, pos, strand) in truth.items():
            coord, start, end, _, _, observed = intervals[name]
            if pos < 0:
                expected = (name, 11, 91, '+')
            elif strand == '+':
                expected = ('A', pos+11, pos+91, '+')
            else:
                right = pos+len(tests[name])
                expected = ('A', right-91, right-11, '-')
            if (coord, int(start), int(end), observed) != expected or audit[name] != decision:
                raise ValueError(f'control failed for {name}: {audit[name]} {intervals[name]}')
            print(name, case, decision, audit[name], *expected, sep='\t', file=f)


if __name__ == '__main__':
    run(Path(sys.argv[1]))

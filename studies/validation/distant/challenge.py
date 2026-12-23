#!/usr/bin/env python3
"""Generate frozen source-labelled inputs for the distant TE challenge."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import random

DESIGN = 'tevox-distant-v1'
# Number of replicates per case, at each divergence.
PARTITIONS = {'dev': (483703, 8), 'blind': (961387, 24)}
DIVERGENCES = (15, 25, 30)
CASES = ('shared', 'empty', 'unannotated', 'fragment', 'replacement', 'gap',
         'repeat_shared', 'repeat_empty', 'one_sided', 'decoy')
PRESENT = 'PRESENT_ANNOTATED'
MISSING = 'PRESENT_UNANNOTATED'
EMPTY = 'EMPTY_SITE_CONFIRMED'
POSITIVE = {'shared': PRESENT, 'repeat_shared': PRESENT, 'unannotated': MISSING,
            'empty': EMPTY, 'repeat_empty': EMPTY}
LABELS = ('a_id b_id divergence case expected a_contig a_start a_end '
          'b_contig b_start b_end strand family').split()
BASES = 'ACGT'
COMPLEMENT = str.maketrans(BASES, 'TGCA')
CHANGE = {base: BASES.replace(base, '') for base in BASES}
LENGTHS = (120, 165, 210, 260, 340, 415, 510, 630)
LOCKS = {
    'dev': 'd28135c3344afebc78f0d07da397ddd96916b06350cf2fcca7fa0883adb5d35c',
    'blind': '4d68bd87480df300d6adbf025143d292eef5e248a03ccca0cbdb6899f7d9fa2b',
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows):
    with path.open('w', encoding='ascii', newline='') as fh:
        csv.writer(fh, delimiter='\t', lineterminator='\n').writerows(rows)


def reverse(seq):
    return seq.translate(COMPLEMENT)[::-1]


def change(rng, seq, percent, mosaic=False):
    """Substitute an exact rounded number of sites without multiple hits."""
    n = len(seq)
    k = (n * percent + 50) // 100
    positions = []
    if mosaic:
        # Short conserved tracts inside otherwise more diverged flanks.
        free = bytearray([1]) * n
        for offset in range(0, n - 399, 400):
            begin = offset + rng.randrange(337)
            positions.extend(rng.sample(range(begin, begin + 64), 4))
            free[begin:begin + 64] = bytes(64)
        pool = [i for i, use in enumerate(free) if use]
    else:
        pool = range(n)
    positions.extend(rng.sample(pool, k - len(positions)))
    out = list(seq)
    for i in positions:
        out[i] = rng.choice(CHANGE[seq[i]])
    return ''.join(out)


class Source:
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.families = [self.bases(n) for n in LENGTHS]
        self.fasta = {'A': [], 'B': []}
        self.bed = {'A': [], 'B': []}
        self.truth = []

    def bases(self, n):
        return ''.join(self.rng.choices(BASES, k=n))

    def identifier(self, prefix):
        return prefix + format(self.rng.getrandbits(64), '016x')

    def flanks(self, rate, n):
        seq = self.bases(n)
        return seq, change(self.rng, seq, rate, mosaic=True)

    def insert(self, rate):
        """A locus-specific instance of a reused family, and its descendant."""
        index = self.rng.randrange(len(self.families))
        seq = change(self.rng, self.families[index], 5)
        strand = self.rng.choice('+-')
        if strand == '-':
            seq = reverse(seq)
        return seq, change(self.rng, seq, rate), 'F%d' % index, strand

    def pair(self, rate):
        # Each central tract is copied twice. One B copy retains the insertion.
        repeats = [(self.flanks(rate, 640), self.flanks(rate, 640), self.insert(rate))
                   for _ in range(2)]
        flip = self.rng.choice((True, False))
        for index in (0, 1):
            cases = list(CASES[:-2])
            self.rng.shuffle(cases)
            self.contigs(rate, cases + ['one_sided'], flip, {
                'repeat_shared': repeats[index], 'repeat_empty': repeats[1-index]})
            self.contigs(rate, ['decoy'], False, {})
            flip = not flip

    def contigs(self, rate, cases, flip, repeats):
        rng = self.rng
        achr, bchr = self.identifier('ca'), self.identifier('cb')
        query, target, records = [], [], []
        qa = tb = 0
        for case in cases:
            al, bl = self.flanks(rate, rng.randint(3000, 4300))
            ar, br = self.flanks(rate, rng.randint(3000, 4300))
            if case in repeats:
                (la, lb), (ra, rb), element = repeats[case]
                al, bl, ar, br = al+la, bl+lb, ra+ar, rb+br
            else:
                element = self.insert(rate)
            a, b, family, strand = element
            if case in ('empty', 'repeat_empty'):
                b = ''
            elif case == 'fragment':
                keep = rng.randint(len(b)//5, len(b)//3)
                b = rng.choice((b[:keep], b[-keep:]))
            elif case == 'replacement':
                b = self.bases(rng.randint(4*len(b)//5, 6*len(b)//5))
            elif case == 'gap':
                bl, br = bl[:-40], br[40:]
                b = 'N' * (len(b) + 80)
            elif case == 'one_sided':
                # End the B assembly exactly at the left breakpoint.
                b = br = ''
            elif case == 'decoy':
                bl, br = self.bases(len(bl)), self.bases(len(br))
                b = change(rng, a, 3)
            query.extend((al, a, ar))
            target.extend((bl, b, br))
            records.append((case, qa + len(al), len(a), tb + len(bl), len(b),
                            family, strand))
            qa += len(al) + len(a) + len(ar)
            tb += len(bl) + len(b) + len(br)
        self.fasta['A'].append((achr, ''.join(query)))
        seq = ''.join(target)
        self.fasta['B'].append((bchr, reverse(seq) if flip else seq))
        for case, x, n, y, m, family, strand in records:
            aid = self.identifier('a')
            self.bed['A'].append((achr, x, x+n, aid, 0, strand, family, 'DNA'))
            if flip:
                y = tb - y - m
                strand = '-' if strand == '+' else '+'
            bid = '.'
            expected = POSITIVE.get(case, 'UNKNOWN')
            if expected == PRESENT or case == 'decoy':
                bid = self.identifier('b')
                self.bed['B'].append((bchr, y, y+m, bid, 0, strand, family, 'DNA'))
            # A decoy is annotated on B, but that annotation is never a true link.
            if case in ('one_sided', 'decoy'):
                b_truth = ('.', '.', '.', '.')
                bid = '.'
            else:
                b_truth = (bchr, y, y+m, '-' if flip else '+')
            self.truth.append((aid, bid, rate, case, expected, achr, x, x+n,
                               *b_truth, family))

    def write(self, directory):
        for db in ('A', 'B'):
            rows = self.fasta[db]
            self.rng.shuffle(rows)
            with (directory / (db + '.fa')).open('w', encoding='ascii', newline='') as f:
                for chrom, sequence in rows:
                    f.write('>' + chrom + '\n')
                    for i in range(0, len(sequence), 80):
                        f.write(sequence[i:i+80] + '\n')
            table(directory / (db + '.bed'), sorted(self.bed[db]))
        table(directory / 'genomes.tsv', [
            ('genome_id', 'fasta', 'te_annotation', 'max_locus_copies'),
            ('A', 'A.fa', 'A.bed', 1), ('B', 'B.fa', 'B.bed', 1)])
        table(directory / 'truth.tsv', [LABELS] + sorted(self.truth))


def generate(split, directory):
    seed, count = PARTITIONS[split]
    source = Source(seed)
    for rate in DIVERGENCES:
        for _ in range(count // 2):
            source.pair(rate)
    counts = Counter((row[2], row[3]) for row in source.truth)
    if counts != {(d, case): count for d in DIVERGENCES for case in CASES}:
        raise ValueError('bad challenge dimensions')
    for db in ('A', 'B'):
        ids = [row[3] for row in source.bed[db]]
        names = [row[0] for row in source.fasta[db]]
        if len(set(ids)) != len(ids) or len(set(names)) != len(names):
            raise ValueError('nonunique synthetic identifiers')
    directory.mkdir(parents=True, exist_ok=False)
    source.write(directory)
    hashes = {f.name: digest(f) for f in sorted(directory.iterdir())}
    fingerprint = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    if LOCKS[split] != fingerprint:
        raise ValueError('generated inputs differ from frozen partition')
    manifest = dict(design=DESIGN, split=split, seed=seed, cases=CASES,
                    divergence_percent=DIVERGENCES, replicates_per_stratum=count,
                    source_loci=len(source.truth), source_sha256=digest(Path(__file__)),
                    partition_sha256=fingerprint, files=hashes)
    (directory / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--split', choices=sorted(PARTITIONS), required=True)
    parser.add_argument('--output', type=Path, required=True, help='fresh output directory')
    args = parser.parse_args()
    print(generate(args.split, args.output)['partition_sha256'])

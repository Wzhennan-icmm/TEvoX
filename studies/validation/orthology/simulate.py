#!/usr/bin/env python3
"""Generate two artificial assemblies, gapped common-coordinate chains and source truth."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random


PARTITIONS = {'dev': (731941, 4), 'holdout': (2948173, 12)}
RATES = (15, 25, 30)
LENGTHS = (120, 175, 220, 310, 420, 600, 815, 1200)
SAMPLES = ('A', 'B')
ASSEMBLIES = ('common', *SAMPLES)
REPEATS = ('repeat_shared', 'repeat_empty', 'repeat_unannotated')
ORDINARY = ('shared', 'empty', 'unannotated', 'fragment', 'replacement',
            'tandem', 'family_shift', 'gap')
SPECIAL = ('one_sided', 'nonhomologous', 'ambiguous')
CASES = (*ORDINARY, *REPEATS, *SPECIAL)
PRESENT = 'PRESENT_ANNOTATED'
EMPTY = 'EMPTY_SITE_CONFIRMED'
UNANNOTATED = 'PRESENT_UNANNOTATED'
CALLABLE = {'shared': PRESENT, 'empty': EMPTY, 'unannotated': UNANNOTATED}
FIELDS = ('a_id b_id divergence case expected a_contig a_start a_end '
          'b_contig b_start b_end strand family common_contig common_start common_end').split()
DNA = 'ACGT'
OTHER = {base: DNA.replace(base, '') for base in DNA}
LOCKS = {
    'dev': '292b6ea5e50b732e261e1fd4081507961314f0eb72f3fab1b044716efab238fb',
    'holdout': '8af929c55f5a85b24447d18d44387bedd5c6e083fef5a8f5b0176a9f6842d8b8',
}


def reverse(seq):
    return seq.translate(str.maketrans(DNA, 'TGCA'))[::-1]


def orient(start, end, size, flip):
    return (size - end, size - start) if flip else (start, end)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows):
    with path.open('w', encoding='ascii', newline='') as f:
        csv.writer(f, delimiter='\t', lineterminator='\n').writerows(rows)


def chain(t, nt, q, nq, flip, number, blocks):
    """Write UCSC target-forward, query-strand coordinates."""
    score = 50 * sum(size for _, _, size in blocks)
    x, y, size = blocks[-1]
    lines = [f'chain {score} {t} {nt} + {blocks[0][0]} {x+size} '
             f'{q} {nq} {"-" if flip else "+"} {blocks[0][1]} {y+size} {number}']
    for (x, y, size), (u, v, _) in zip(blocks, blocks[1:]):
        dt, dq = u - x - size, v - y - size
        if min(dt, dq) < 0 or dt + dq == 0:
            raise ValueError('overlapping or unmerged chain blocks')
        lines.append(f'{size}\t{dt}\t{dq}')
    return '\n'.join(lines + [str(blocks[-1][2]), '', ''])


class Region:
    """Track forward sequence offsets as the synthetic history is assembled."""
    def __init__(self):
        self.seq = {db: [] for db in ASSEMBLIES}
        self.offset = dict.fromkeys(ASSEMBLIES, 0)
        self.blocks = {db: [] for db in SAMPLES}
        self.records = []

    def append(self, strings, matches=()):
        for db, left, right in matches:
            length = len(strings[db]) - left - right
            if length <= 0 or len(strings[db]) != len(strings['common']):
                raise ValueError('bad aligned segment')
            x, y = self.offset['common'] + left, self.offset[db] + left
            blocks = self.blocks[db]
            if blocks:
                u, v, size = blocks[-1]
                if (x, y) == (u+size, v+size):
                    blocks[-1] = (u, v, size+length)
                    continue
            blocks.append((x, y, length))
        for db in ASSEMBLIES:
            self.seq[db].append(strings[db])
            self.offset[db] += len(strings[db])


class Simulation:
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.templates = [self.bases(n) for n in LENGTHS]
        self.fasta = {db: [] for db in ASSEMBLIES}
        self.bed = {db: [] for db in SAMPLES}
        self.chains = {db: [] for db in SAMPLES}
        self.truth = []

    def bases(self, n):
        return ''.join(self.rng.choices(DNA, k=n))

    def identifier(self, prefix):
        return prefix + format(self.rng.getrandbits(64), '016x')

    def homologs(self, seq, rate):
        # Split the fixed number of differences between two descendant branches.
        edits = self.rng.sample(range(len(seq)), (len(seq)*rate + 50)//100)
        parts = {'common': seq}
        for j, db in enumerate(SAMPLES):
            child = list(seq)
            for i in edits[j::2]:
                child[i] = self.rng.choice(OTHER[seq[i]])
            parts[db] = ''.join(child)
        return parts

    def core(self, rate):
        family = self.rng.randrange(len(self.templates))
        strand = self.rng.choice('+-')
        founder = self.homologs(self.templates[family], 10)['A']
        element = self.homologs(reverse(founder) if strand == '-' else founder, rate)
        return (f'F{family}', strand, element, self.homologs(self.bases(700), rate),
                self.homologs(self.bases(700), rate))

    def background(self, region, rate, case):
        # Independently sized unaligned sequence between conserved islands.
        for _ in range(4):
            region.append({db: self.bases(self.rng.randint(80, 370)) for db in ASSEMBLIES})
            segment = self.homologs(self.bases(self.rng.randint(60, 210)), rate)
            if case == 'nonhomologous':
                segment['B'] = self.bases(len(segment['B']))
            region.append(segment, [(db, 0, 0) for db in SAMPLES])
        region.append({db: self.bases(self.rng.randint(60, 170)) for db in ASSEMBLIES})

    def flank(self, region, core, left, case):
        # Sparse blocks within the 700 bp homologous flank. Preserve final
        # junction anchors, occasionally omitting up to 8 unaligned bases.
        if case == 'one_sided' and not left:
            core = dict(core, B='')
        if case == 'nonhomologous':
            core = dict(core, B=self.bases(700))
        intervals = [(45, 129), (251, 359), (544, 700)]
        if not left:
            intervals = [(700-b, 700-a) for a, b in reversed(intervals)]
        start = 0
        for a, b in intervals:
            region.append({db: seq[start:a] for db, seq in core.items()})
            matches = []
            for db in SAMPLES:
                if not core[db] or (db == 'B' and case == 'nonhomologous'):
                    continue
                trim = self.rng.choice((0, 0, 0, 2, 5, 8))
                matches.append((db, trim if a == 0 else 0, trim if b == 700 else 0))
            region.append({db: seq[a:b] for db, seq in core.items()}, matches)
            start = b
        region.append({db: seq[start:] for db, seq in core.items()})

    def event(self, region, rate, case, core, inherited):
        family, strand, te, left, right = core
        self.background(region, rate, case)
        self.flank(region, left, True, case)
        target = te['B']
        n = len(target)
        expected = CALLABLE.get(case[7:] if case.startswith('repeat_') else case, 'UNKNOWN')
        annotations = [(0, n)] if expected == PRESENT or case in ('ambiguous', 'nonhomologous') else []
        if expected == EMPTY or case == 'one_sided':
            target = ''
        elif case == 'fragment':
            keep = self.rng.randint(n//5, n//3)
            target = self.rng.choice((target[:keep], target[-keep:]))
        elif case == 'replacement':
            target = self.bases(n)
        elif case == 'tandem':
            target = target + self.bases(12) + target
            annotations = [(0, n), (n+12, 2*n+12)]
        elif case == 'family_shift':
            # A new copy of the same family at a different breakpoint.
            spacer = self.rng.randint(85, 180)
            donor = self.templates[int(family[1:])]
            target = self.bases(spacer) + (reverse(donor) if strand == '-' else donor)
            annotations = [(spacer, spacer+n)]
        elif case == 'gap':
            target = 'N' * n
        start = region.offset.copy()
        strings = {'common': te['common'] if inherited else '', 'A': te['A'], 'B': target}
        matches = []
        if inherited:
            matches.append(('A', 12, 9))
            if expected in (PRESENT, UNANNOTATED) or case == 'ambiguous':
                matches.append(('B', 9, 14))
        region.append(strings, matches)
        region.records.append((case, family, strand, start, region.offset.copy(), annotations, expected))
        self.flank(region, right, False, case)
        if case != 'one_sided':
            self.background(region, rate, case)

    def save_region(self, region, rate, flip_a, flip_b, special=None):
        names = {db: self.identifier('c') for db in ASSEMBLIES}
        flips = {'common': False, 'A': flip_a, 'B': flip_b}
        size = region.offset
        for db in ASSEMBLIES:
            seq = ''.join(region.seq[db])
            self.fasta[db].append((names[db], reverse(seq) if flips[db] else seq))
        copies = [names['B']]
        if special == 'ambiguous':
            copies.append(self.identifier('c'))
            self.fasta['B'].append((copies[-1], self.fasta['B'][-1][1]))
        for db in SAMPLES:
            if db == 'B' and special == 'nonhomologous':
                continue
            for name in copies if db == 'B' else [names[db]]:
                self.chains[db].append(chain(names['common'], size['common'], name, size[db],
                                             flips[db], int(name[-7:], 16)+1, region.blocks[db]))
        for case, family, strand, start, end, annotations, expected in region.records:
            aid, bid = self.identifier('a'), '.'
            x, y = orient(start['A'], end['A'], size['A'], flip_a)
            self.bed['A'].append((names['A'], x, y, aid, 0, '-' if flip_a ^ (strand == '-') else '+',
                                  family, 'DNA'))
            for chrom in copies:
                for a, b in annotations:
                    u, v = orient(start['B']+a, start['B']+b, size['B'], flip_b)
                    member = self.identifier('b')
                    self.bed['B'].append((chrom, u, v, member, 0, '-' if flip_b ^ (strand == '-') else '+',
                                          family, 'DNA'))
                    if expected == PRESENT:
                        bid = member
            u, v = orient(start['B'], end['B'], size['B'], flip_b)
            dest = (names['B'], u, v, '-' if flip_a ^ flip_b else '+')
            if case in SPECIAL:
                dest = ('.', '.', '.', '.')
            self.truth.append((aid, bid, rate, case, expected, names['A'], x, y, *dest,
                               family, names['common'], start['common'], end['common']))

    def batch(self, rate, rep):
        repeat = self.core(rate)
        ordinary = list(ORDINARY)
        self.rng.shuffle(ordinary)
        groups = [ordinary[i::3] + [case] for i, case in enumerate(REPEATS)]
        for group in groups:
            self.rng.shuffle(group)
        groups.extend([[case] for case in SPECIAL])
        for index, cases in enumerate(groups):
            region = Region()
            for case in cases:
                core = repeat if case in REPEATS else self.core(rate)
                self.event(region, rate, case, core, (rep + CASES.index(case)) % 2)
            self.save_region(region, rate, bool((rep + index) % 2), bool(((rep + index)//2) % 2),
                             cases[0] if len(cases) == 1 else None)

    def write(self, folder):
        for db in ASSEMBLIES:
            self.rng.shuffle(self.fasta[db])
            with (folder / f'{db}.fa').open('w', encoding='ascii', newline='') as f:
                for name, seq in self.fasta[db]:
                    f.write('>' + name + '\n')
                    for offset in range(0, len(seq), 80):
                        f.write(seq[offset:offset+80] + '\n')
        for db in SAMPLES:
            table(folder / f'{db}.bed', sorted(self.bed[db]))
            self.rng.shuffle(self.chains[db])
            path = folder / f'commonTo{db}.over.chain.gz'
            with gzip.GzipFile(filename=str(path), mode='wb', compresslevel=9, mtime=0) as f:
                f.write(''.join(self.chains[db]).encode('ascii'))
        table(folder / 'genomes.tsv', [('genome_id', 'fasta', 'te_annotation', 'max_locus_copies'),
                                        ('A', 'A.fa', 'A.bed', 1), ('B', 'B.fa', 'B.bed', 1)])
        table(folder / 'chains.tsv', [('genome_id', 'path'), ('A', 'commonToA.over.chain.gz'),
                                       ('B', 'commonToB.over.chain.gz')])
        table(folder / 'truth.tsv', [FIELDS] + sorted(self.truth))


# Additional digests over the original frozen files with just the two
# gzip streams decoded. Compression output can vary across zlib releases.
CONTENT_LOCKS = {
    'dev': '34e50b68bca01569df6c031c940a2ede1d854cfd141a112ce0a746d8262d4b27',
    'holdout': '030dc43205d77be7306878f0b20b5c0f3ec053ba8ee8a9c0b1f40979b2a08c1f',
}


def generate(split, folder):
    seed, count = PARTITIONS[split]
    folder.mkdir(parents=True, exist_ok=False)
    sim = Simulation(seed)
    for rate in RATES:
        for rep in range(count):
            sim.batch(rate, rep)
    if Counter((r[2], r[3]) for r in sim.truth) != {(d, c): count for d in RATES for c in CASES}:
        raise ValueError('incomplete design')
    sim.write(folder)
    files = {p.name: digest(p) for p in sorted(folder.iterdir())}
    fingerprint = hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
    content = files.copy()
    for p in folder.glob('*.gz'):
        content[p.name] = hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()
    canonical = hashlib.sha256(json.dumps(content, sort_keys=True).encode()).hexdigest()
    if canonical != CONTENT_LOCKS[split]:
        raise ValueError('generated partition differs from frozen inputs')
    manifest = dict(design='tevox-orthology-v1', split=split, seed=seed, cases=CASES,
                    rates=RATES, replicates_per_stratum=count, source_loci=len(sim.truth),
                    source_sha256=digest(Path(__file__)), partition_sha256=fingerprint, files=files,
                    content_sha256=canonical, original_encoding=fingerprint == LOCKS[split])
    (folder / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
    return manifest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--split', required=True, choices=sorted(PARTITIONS))
    p.add_argument('--output', type=Path, required=True, help='a new output directory')
    args = p.parse_args()
    print(generate(args.split, args.output)['partition_sha256'])

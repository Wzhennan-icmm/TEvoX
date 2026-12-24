#!/usr/bin/env python3
"""Audit exact scaffold components embedded in explicitly named chromosomes.

Only --emit-fasta writes a reduced assembly. Use the resulting FASTA in a
fresh mapping run. Original records and files are never modified.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from typing import NamedTuple

from tevox_locate import fasta_records

VERSION = '0.5.0-alpha.15'
DNA = b'ACGTRYMKSWBDHVN'
COMPLEMENT = bytes.maketrans(DNA, b'TGCAYRKMSWVHDBN')
EDGE = 100
MIN_BP = 10000
PREFIX = 48
FIELDS = 'contig length chromosome start end strand'.split()


class Record(NamedTuple):
    contig: str
    length: int
    called: int
    sha256: str
    primary: int
    called_ends: int
    words64: int
    exact_cap2: int


class Match(NamedTuple):
    contig: str
    length: int
    chromosome: str
    start: int
    end: int
    strand: str
    left_N: int
    right_N: int


def reverse(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def primary_ids(path):
    with path.open() as f:
        names = [x.strip() for x in f if x.strip() and not x.startswith('#')]
    if (not names or len(set(names)) != len(names) or
            any(len(name.split()) != 1 for name in names)):
        raise ValueError('need one unique primary sequence identifier per line')
    return set(names)


def load(path, primary):
    sequences = {}
    for name, seq in fasta_records(path):
        if not seq or seq.translate(None, DNA):
            raise ValueError(f'empty or invalid DNA sequence {name}')
        sequences[name] = seq
    missing = primary - sequences.keys()
    if missing:
        raise ValueError(f'missing primary record {min(missing)}')
    return sequences


def edge_index(seqs, primary):
    starts = defaultdict(list)
    ends = defaultdict(dict)
    for name in sorted(primary):
        seq = seqs[name]
        starts[bytes(seq[:PREFIX])].append((name, 0, 0))
        ends[name][len(seq)] = 0
        for gap in re.finditer(b'N{%d,}' % EDGE, seq):
            width = gap.end() - gap.start()
            ends[name][gap.start()] = width
            start = gap.end()
            if start + MIN_BP <= len(seq):
                starts[bytes(seq[start:start+PREFIX])].append((name, start, width))
    return starts, ends


def unique(seqs, primary, seq):
    # A second exact match even within a larger component is a veto.
    # Start one base after the previous hit so overlapping copies count.
    seen = False
    for query in (seq, reverse(seq)):
        for name in sorted(primary):
            chrom = seqs[name]
            pos = chrom.find(query)
            if pos >= 0:
                if seen or chrom.find(query, pos+1) >= 0:
                    return False
                seen = True
    return seen


def distinct_words(seq):
    words = set()
    for i in range(0, len(seq)-5, max(1, len(seq)//8192)):
        word = bytes(seq[i:i+6])
        if not word.translate(None, b'ACGT'):
            words.add(word)
            if len(words) >= 64:
                break
    return len(words)


def screening(record):
    if record.primary:
        return 'PRIMARY'
    if record.length < MIN_BP:
        return 'SHORT'
    if 20*record.called < 19*record.length or not record.called_ends:
        return 'AMBIGUOUS_BASES'
    return None


def candidates(seqs, primary):
    starts, ends = edge_index(seqs, primary)
    records, matches = [], []
    for name, seq in seqs.items():
        size = len(seq)
        called = sum(seq.count(base) for base in b'ACGT')
        tips = int(seq[0] in b'ACGT' and seq[-1] in b'ACGT')
        r = Record(name, size, called, sha256(seq).hexdigest(), int(name in primary), tips, 0, 0)
        if screening(r) is None:
            hits = []
            for direction, query in (('+', seq), ('-', reverse(seq))):
                for chrom, start, left in starts.get(bytes(query[:PREFIX]), ()):
                    end = start + size
                    if (end in ends[chrom] and (start or end < len(seqs[chrom]))
                            and seqs[chrom].startswith(query, start)):
                        hits.append(Match(name, size, chrom, start, end, direction,
                                          left, ends[chrom][end]))
            if hits:
                matches.extend(hits)
                single = len(hits) == 1 and unique(seqs, primary, seq)
                r = r._replace(words64=distinct_words(seq), exact_cap2=1 if single else 2)
        records.append(r)
    return records, matches


def conflicts(matches):
    # Mark both sides of every overlap, including nested chains.
    previous, right, owner = None, 0, None
    bad = set()
    for m in sorted(matches, key=lambda x: (x.chromosome, x.start)):
        if m.chromosome == previous and m.start < right:
            bad.update((m.contig, owner))
        if m.chromosome != previous or m.end > right:
            previous, right, owner = m.chromosome, m.end, m.contig
    return bad


def table(path, fields, rows):
    with path.open('x', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def read(path, kind):
    with path.open(newline='') as f:
        rows = csv.reader(f, delimiter='\t')
        if next(rows, None) != list(kind._fields):
            raise ValueError(f'invalid header in {path}')
        types = tuple(kind.__annotations__.values())
        for row in rows:
            if len(row) != len(types):
                raise ValueError(f'invalid row in {path}')
            yield kind(*(cast(val) for cast, val in zip(types, row)))


def replay(path):
    records = list(read(path/'records.tsv', Record))
    matches = list(read(path/'matches.tsv', Match))
    by_name = {r.contig: r for r in records}
    if (len(by_name) != len(records) or not any(r.primary for r in records)
            or len(set(matches)) != len(matches)):
        raise ValueError('missing primary or duplicate evidence')
    by_source = Counter(m.contig for m in matches)
    for r in records:
        count = by_source[r.contig]
        if (not r.contig or len(r.contig.split()) != 1 or r.length <= 0
                or not 0 <= r.called <= r.length or not re.fullmatch('[0-9a-f]{64}', r.sha256)
                or r.primary not in (0, 1) or r.called_ends not in (0, 1)
                or not 0 <= r.words64 <= 64 or r.exact_cap2 not in (0, 1, 2)
                or (count and (screening(r) or r.exact_cap2 < min(2, count)))
                or (not count and (r.words64 or r.exact_cap2))):
            raise ValueError(f'inconsistent record {r.contig}')
    for m in matches:
        chrom = by_name.get(m.chromosome)
        if (m.contig not in by_name or not chrom or not chrom.primary
                or m.length != by_name[m.contig].length or m.end-m.start != m.length
                or not 0 <= m.start < m.end <= chrom.length or m.strand not in ('+', '-')
                or not (m.start or m.end < chrom.length)
                or not (EDGE <= m.left_N <= m.start or m.start == m.left_N == 0)
                or not (EDGE <= m.right_N <= chrom.length-m.end or
                        chrom.length-m.end == m.right_N == 0)):
            raise ValueError(f'inconsistent component {m.contig}')
    return records, matches


def decide(records, matches, out):
    bad = conflicts(matches)
    by_source = defaultdict(list)
    for m in matches:
        by_source[m.contig].append(m)
    audit, calls = [], {}
    for r in records:
        hits = by_source[r.contig]
        status = screening(r)
        if status is None:
            if not hits:
                status = 'NO_COMPONENT'
            elif r.exact_cap2 != 1:
                status = 'MULTIPLE'
            elif r.words64 < 64:
                status = 'LOW_COMPLEXITY'
            elif r.contig in bad:
                status = 'OVERLAP'
            else:
                status = 'ALIAS'
                calls[r.contig] = hits[0]
        audit.append((r.contig, len(hits), status))
    table(out/'records.tsv', Record._fields, records)
    table(out/'matches.tsv', Match._fields, matches)
    table(out/'audit.tsv', 'contig components decision'.split(), audit)
    table(out/'aliases.tsv', FIELDS, sorted((m[:6] for m in calls.values()), key=lambda x: x[2:]))
    print(dict(Counter(r[-1] for r in audit)), sum(m.length for m in calls.values()), 'alias bp')
    return calls


def write_assembly(path, sequences, omit):
    with path.open('xb') as raw, gzip.GzipFile(filename='', mode='wb',
            fileobj=raw, compresslevel=1, mtime=0) as out:
        for name, seq in sequences.items():
            if name not in omit:
                out.write(b'>' + name.encode() + b'\n')
                out.write(seq)
                out.write(b'\n')


def project(path, records, aliases, out):
    lengths = {r.contig: r.length for r in records}
    with path.open() as f, (out/'intervals.bed').open('x') as dest:
        for i, line in enumerate(f, 1):
            if line.startswith('#') or not line.strip():
                dest.write(line)
                continue
            row = line.rstrip('\r\n').split('\t')
            if len(row) not in (3, 4, 5, 6) or (len(row) == 6 and row[5] not in ('+', '-', '.')):
                raise ValueError(f'expected BED3 to BED6 on line {i}')
            name, a, b = row[0], int(row[1]), int(row[2])
            if name not in lengths or not 0 <= a <= b <= lengths[name]:
                raise ValueError(f'invalid interval on line {i}')
            if name in aliases:
                m = aliases[name]
                if m.strand == '-':
                    a, b = m.length-b, m.length-a
                    if len(row) == 6:
                        row[5] = {'-': '+', '+': '-', '.': '.'}[row[5]]
                row[:3] = [m.chromosome, str(m.start+a), str(m.start+b)]
            dest.write('\t'.join(row)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--fasta', type=Path, help='whole assembly, FASTA or FASTA.gz')
    mode.add_argument('--replay', type=Path, help='recompute decisions from saved measurements')
    parser.add_argument('--chromosomes', type=Path, help='primary IDs, one per line, required with --fasta')
    parser.add_argument('--output', type=Path, required=True, help='new output directory')
    parser.add_argument('--emit-fasta', action='store_true', help='write assembly.fa.gz without aliases')
    parser.add_argument('--intervals', type=Path, help='also project BED3 to BED6 into intervals.bed')
    args = parser.parse_args()
    if args.replay and (args.emit_fasta or args.chromosomes):
        parser.error('--emit-fasta and --chromosomes require --fasta')
    if args.fasta and not args.chromosomes:
        parser.error('--fasta requires --chromosomes')
    if args.output.exists():
        parser.error('use a new output directory')
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out = Path(tmp)/'result'
            out.mkdir()
            if args.fasta:
                primary = primary_ids(args.chromosomes)
                seqs = load(args.fasta, primary)
                records, matches = candidates(seqs, primary)
            else:
                records, matches = replay(args.replay)
            aliases = decide(records, matches, out)
            if args.intervals:
                project(args.intervals, records, aliases, out)
            if args.emit_fasta:
                write_assembly(out/'assembly.fa.gz', seqs, aliases)
            out.rename(args.output)
    except (ValueError, OSError, EOFError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Screen two carriers of short putative ancient insertions against a TE library.

This is a homology screen only. A joint hit requires review of family aliases,
nonlocal copies, orthology and empty sites before any phylogenetic use.
"""
import argparse
from collections import Counter, defaultdict
import csv
import math
from pathlib import Path
import re
import subprocess
from typing import NamedTuple

from tevox_orthology import sequences

VERSION = '0.5.0-alpha.12'
SCANNER = Path(__file__).resolve().with_name('tevox-ancient-scan')
HEADER = ['locus_id', 'left_id', 'right_id']
FIELDS = ['strand', 'qstart', 'qend', 'rstart', 'rend', 'bits', 'entropy']
COLUMNS = HEADER + ['status', 'reference', 'n_passing', 'cutoff_bits', 'overlap'] + [
    side + '_' + field for side in ('left', 'right') for field in FIELDS]


class Hit(NamedTuple):
    strand: str
    qstart: int
    qend: int
    rstart: int
    rend: int
    bits: float
    entropy: float


def entropy(seq):
    """Shannon entropy of overlapping 3-mers, in bits."""
    counts = Counter(seq[i:i+3] for i in range(len(seq)-2))
    n = sum(counts.values())
    return -sum((v/n)*math.log2(v/n) for v in counts.values())


def read_pairs(path):
    pairs = {}
    used = set()
    with path.open() as stream:
        table = csv.reader(stream, delimiter='\t')
        if next(table, None) != HEADER:
            raise ValueError('pairs must start with ' + ' '.join(HEADER))
        for locus, a, b in table:
            if (locus in pairs or a == b or a in used or b in used or
                    any(not key or re.search(r'\s', key) for key in (locus, a, b))):
                raise ValueError('duplicate or invalid pair at ' + locus)
            used.update((a, b))
            pairs[locus] = (a, b)
    if not pairs:
        raise ValueError('no pairs')
    return pairs


def scan(library, queries, scanner, exhaustive=False):
    """Send only sequences to the helper. Index-based IDs avoid name truncation."""
    if not library or any(not re.fullmatch(b'[ACGTN]+', s) for s in library.values()):
        raise ValueError('need a nonempty ACGTN library')
    if not queries or any(not re.fullmatch(b'[ACGT]{1,2000}', s) for s in queries.values()):
        raise ValueError('need unambiguous queries of 1-2000 bp')
    refs, names = list(library), list(queries)
    data = [f'{len(refs)} {len(names)}'.encode(), *library.values(), *queries.values(), b'']
    cmd = [str(scanner)] + (['--exhaustive'] if exhaustive else [])
    raw = subprocess.run(cmd, input=b'\n'.join(data),
                         stdout=subprocess.PIPE, check=True).stdout
    hits = {name: defaultdict(list) for name in queries}
    for line in raw.decode().splitlines():
        i, j, strand, x, y, a, b, score = line.split()
        name, ref = names[int(i)], refs[int(j)]
        x, y, a, b = map(int, (x, y, a, b))
        h = Hit(strand, x, y, a, b, float(score), entropy(bytes(queries[name][x:y])))
        hits[name][ref].append(h)
    return hits


def overlap(x, y):
    shared = max(0, min(x.rend, y.rend)-max(x.rstart, y.rstart))
    return shared/max(x.rend-x.rstart, y.rend-y.rstart)


def verdict(x, y, lengths, cutoff):
    if overlap(x, y) < .6:
        return 'DISCORDANT'
    if min(x.bits, y.bits) < cutoff:
        return 'WEAK'
    if any(h.qend-h.qstart < max(40, .4*n) for h, n in zip((x, y), lengths)):
        return 'SHORT'
    if min(x.entropy, y.entropy) < 4:
        return 'LOW_COMPLEXITY'
    return 'REVIEW'


def classify(a, b, hits, queries, cutoff, blocked):
    """Retain the best joint result and all passing references for auditing."""
    candidates = []
    passing = set()
    lengths = len(queries[a]), len(queries[b])
    for ref in sorted(hits[a].keys() & hits[b].keys()):
        for x in hits[a][ref]:
            for y in hits[b][ref]:
                status = verdict(x, y, lengths, cutoff)
                if status == 'REVIEW':
                    passing.add(ref)
                    if ref in blocked:
                        status = 'EXCLUDED'
                rank = (status == 'EXCLUDED', status == 'REVIEW', status != 'DISCORDANT',
                        min(x.bits, y.bits), x.bits+y.bits)
                candidates.append((rank, status, ref, x, y))
    if not candidates:
        return ['NO_SHARED_HIT', '.', 0, round(cutoff, 4), '.', *(['.']*(2*len(FIELDS)))], passing
    _, status, ref, x, y = max(candidates, key=lambda c: c[0])
    details = [h[:5] + (round(h.bits, 4), round(h.entropy, 4)) for h in (x, y)]
    return [status, ref, len(passing), round(cutoff, 4), round(overlap(x, y), 4),
            *details[0], *details[1]], passing


def screen(library, data, pairs, blocked, scanner, exhaustive=False):
    """Use one search-size penalty across every carrier of every requested pair."""
    if blocked - library.keys():
        raise ValueError('excluded reference absent from library')
    queries = {}
    for a, b in pairs.values():
        for key in (a, b):
            if key not in data:
                raise ValueError('missing query ' + key)
            queries[key] = data[key]
    hits = {} if exhaustive else scan(library, queries, scanner)
    cutoff = math.log2(2*sum(map(len, library.values()))*sum(map(len, queries.values()))/.05)
    for locus, (a, b) in pairs.items():
        if exhaustive:
            # Full scans return two paths per reference. Limit memory to one pair.
            hits = scan(library, {a:queries[a], b:queries[b]}, scanner, exhaustive=True)
        result, passing = classify(a, b, hits, queries, cutoff, blocked)
        yield [locus, a, b, *result], passing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', action='version', version='%(prog)s ' + VERSION)
    parser.add_argument('--queries', type=Path, required=True, help='FASTA, unambiguous short DNA')
    parser.add_argument('--pairs', type=Path, required=True, help='TSV with locus_id left_id right_id')
    parser.add_argument('--library', type=Path, required=True, help='FASTA with unique sequence IDs')
    parser.add_argument('--exclude-refs', type=Path, help='veto IDs, one exact reference per line')
    parser.add_argument('--scanner', type=Path, default=SCANNER, help='path to tevox-ancient-scan')
    parser.add_argument('--exhaustive', action='store_true',
                        help='full local DP per reference strand, expensive, use for small panels')
    parser.add_argument('--output', type=Path, required=True, help='new TSV, 0-based half-open coordinates')
    args = parser.parse_args()
    try:
        blocked = set(args.exclude_refs.read_text().split()) if args.exclude_refs else set()
        rows = [row for row, _ in screen(sequences(args.library), sequences(args.queries),
                                         read_pairs(args.pairs), blocked, args.scanner.resolve(),
                                         args.exhaustive)]
        with args.output.open('x') as out:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            writer.writerow(COLUMNS)
            writer.writerows(rows)
    except IndexError:
        parser.error('empty FASTA identifier or invalid scanner indices')
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

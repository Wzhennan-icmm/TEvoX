#!/usr/bin/env python3
"""Look for paired contiguous or interrupted TE fragments. Review leads only."""
import argparse
import csv
from collections import Counter, defaultdict
import itertools
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from typing import NamedTuple

VERSION = '0.5.0-alpha.14'
PAIRS = ['locus_id', 'left_id', 'right_id']
BLAST = '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq'
VETO = re.compile(r'DNA[._ -]*REP[._ -]*1(?![0-9])|(?:^|[^A-Z0-9])D?INE[._ -]*1(?![0-9])|TART', re.I)


class Hit(NamedTuple):
    query: str
    ref: str
    length: int
    strand: str
    qs: int
    qe: int
    rs: int
    re: int
    bits: float
    entropy: float


class PathHit(NamedTuple):
    parts: tuple
    bits: float
    covered: int
    qgap: int
    rgap: int

    def describe(self):
        return [self.parts[0].strand, self.covered, round(self.bits, 4),
                ','.join(f'{p.qs}-{p.qe}' for p in self.parts),
                ','.join(f'{p.rs}-{p.re}' for p in self.parts)]


def entropy(seq):
    seq = seq.replace('-', '')
    if len(seq) < 3 or 'N' in seq:
        return 0.
    n = len(seq) - 2
    counts = Counter(seq[i:i+3] for i in range(n))
    return -sum(c/n * math.log2(c/n) for c in counts.values())


def identifier(value):
    return bool(value) and value != '.' and not any(c.isspace() for c in value)


def convert(row):
    """BLASTN tabular coordinates to native query and reference half-open ranges."""
    query, ref, n, qs, qe, rs, re_, bits, e, identity, length, qseq, rseq = row
    qs, qe, rs, re_, n, length = map(int, (qs, qe, rs, re_, n, length))
    qseq, rseq = qseq.upper(), rseq.upper()
    if (not 0 <= float(e) <= 10 or not 0 <= float(identity) <= 100 or
            len(qseq) != length or len(rseq) != length or
            len(qseq.replace('-', '')) != abs(qe-qs)+1 or
            len(rseq.replace('-', '')) != abs(re_-rs)+1 or
            any(x not in 'ACGTN-' for x in qseq+rseq)):
        raise ValueError('invalid BLASTN metrics, sequence or coordinates')
    strand = '+' if (qs <= qe) == (rs <= re_) else '-'
    return Hit(query, ref, n, strand, min(qs, qe)-1, max(qs, qe), min(rs, re_)-1, max(rs, re_),
               float(bits), round(min(entropy(qseq), entropy(rseq)), 6))


def parse_hits(stream, prepared=False):
    table = csv.reader(stream, delimiter='\t')
    if prepared and next(table, None) != list(Hit._fields):
        raise ValueError('invalid prepared HSP header')
    for row in table:
        if prepared:
            q, r, n, s, x, y, a, b, score, ent = row
            h = Hit(q, r, int(n), s, int(x), int(y), int(a), int(b), float(score), float(ent))
        else:
            h = convert(row)
        if (not identifier(h.query) or not identifier(h.ref) or h.strand not in ('+', '-') or
                not 0 <= h.qs < h.qe <= h.length or not 0 <= h.rs < h.re or
                not math.isfinite(h.bits) or h.bits <= 0 or not 0 <= h.entropy <= 6):
            raise ValueError('invalid HSP at ' + h.query)
        yield h


def read_pairs(stream):
    pairs, seen = {}, set()
    rows = csv.reader(stream, delimiter='\t')
    if next(rows, None) != PAIRS:
        raise ValueError('expected ' + ' '.join(PAIRS))
    for k, a, b in rows:
        if (k in pairs or a == b or a in seen or b in seen or
                not all(map(identifier, (k, a, b)))):
            raise ValueError('duplicate or invalid pair at ' + k)
        pairs[k] = (a, b)
        seen.update([a, b])
    if not pairs:
        raise ValueError('empty pair list')
    return pairs


def path(parts):
    x = parts[0]
    score, covered, qgap, rgap = x.bits, x.qe-x.qs, 0, 0
    if len(parts) == 2:
        y = parts[1]
        if x.strand != y.strand:
            return None
        # Parts are ordered by forward reference coordinate, including the
        # minus strand where the later part has the smaller query coordinate.
        qgap = y.qs-x.qe if x.strand == '+' else x.qs-y.qe
        rgap = y.rs-x.re
        if min(qgap, rgap) < -8 or not 16 <= max(qgap, rgap) <= 512:
            return None
        covered += y.qe-y.qs + min(qgap, 0)
        score += y.bits - 18 - 2*(max(0, -qgap)+max(0, -rgap))
    if score < 47 or covered < 40 or 5*covered < 2*x.length:
        return None
    return PathHit(parts, score, covered, qgap, rgap)


def paths(hits, blocked):
    pool = sorted({h for h in hits if h.bits >= 27 and min(h.qe-h.qs, h.re-h.rs) >= 24
                   and (blocked or h.entropy >= 4)}, key=lambda h: (h.rs, h.re, h))
    # Excessively repetitive hits are made explicit, never silently pruned.
    if len(pool) > 64:
        return None
    calls = []
    for size in [1, 2]:
        for pieces in itertools.combinations(pool, size):
            hit = path(pieces)
            if hit:
                calls.append(hit)
                if len(calls) > 256:
                    return None
    return calls


def concordant(x, y):
    if len(x.parts) != len(y.parts):
        return False
    for u, v in zip(x.parts, y.parts):
        overlap = min(u.re, v.re)-max(u.rs, v.rs)
        if overlap < 18 or 5*overlap < 3*max(u.re-u.rs, v.re-v.rs):
            return False
    return all(abs(a-b) <= max(12, .2*max(a, b))
               for a, b in [(x.qgap, y.qgap), (x.rgap, y.rgap)])


def score_pair(first, second, blocked):
    """One best placement per reference and mode. Never count HSPs as replicates."""
    vetoes, crowded, leads = [], [], []
    for r in sorted(first.keys() | second.keys()):
        veto = r in blocked or bool(VETO.search(r))
        a, b = [paths(panel.get(r, []), veto) for panel in [first, second]]
        if a is None or b is None:
            crowded.append(r)
            continue
        if veto:
            if a or b:
                vetoes.append(r)
            continue
        for size, mode in [(1, 'SINGLE'), (2, 'SPLIT')]:
            scored = ((min(x.bits, y.bits), x, y) for x in a if len(x.parts) == size
                      for y in b if concordant(x, y))
            best = max(scored, default=None)
            if best:
                value, x, y = best
                leads.append((value, r, mode, x, y))
    leads.sort(key=lambda hit: (-hit[0], hit[1], hit[2]))
    state = ('EXCLUDED' if vetoes else 'REPETITIVE' if crowded else
             'REVIEW' if leads else 'INSUFFICIENT')
    return state, vetoes, crowded, leads


def write(filename, header, rows):
    with filename.open('w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def run(pairs, hits, blocked, folder):
    index = {name:defaultdict(list) for pair in pairs.values() for name in pair}
    lengths = {}
    with (folder/'hsps.tsv').open('w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(Hit._fields)
        for h in hits:
            if h.query not in index or lengths.setdefault(h.query, h.length) != h.length:
                raise ValueError('unexpected query or inconsistent length at ' + h.query)
            index[h.query][h.ref].append(h)
            writer.writerow(h)
    summary, details = [], []
    for k, (a, b) in pairs.items():
        state, vetoes, crowded, leads = score_pair(index[a], index[b], blocked)
        eligible = state == 'REVIEW'
        best = leads[0] if eligible else None
        count = len({r for _, r, _, _, _ in leads}) if eligible else 0
        summary.append([k, a, b, state, count, best[1] if best else '.', best[2] if best else '.',
                        round(best[0], 4) if best else '.', ','.join(vetoes) or '.', ','.join(crowded) or '.'])
        for score, ref, mode, x, y in leads:
            details.append([k, state, ref, mode, round(score, 4), *x.describe(), *y.describe()])
    write(folder/'pairs.tsv', PAIRS+['status', 'references', 'top_reference', 'mode', 'score',
                                    'vetoes', 'repetitive'], summary)
    fields = ['strand', 'covered', 'score', 'query_segments', 'reference_segments']
    write(folder/'leads.tsv', ['locus_id', 'status', 'reference', 'mode', 'score']+
          [side+'_'+key for side in ['left', 'right'] for key in fields], details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    parser.add_argument('--pairs', type=Path, required=True, help='TSV with ' + ' '.join(PAIRS))
    files = parser.add_mutually_exclusive_group(required=True)
    files.add_argument('--blast', type=Path, help='BLASTN table, outfmt "' + BLAST + '"')
    files.add_argument('--hsps', type=Path, help='prepared hsps.tsv for offline replay')
    parser.add_argument('--exclude-refs', type=Path, required=True, help='exact reference IDs, one per line')
    parser.add_argument('--output', type=Path, required=True, help='new directory for audit and leads')
    args = parser.parse_args()
    try:
        if args.output.exists():
            raise ValueError('use a new output directory')
        with args.pairs.open() as stream:
            pairs = read_pairs(stream)
        blocked = set(args.exclude_refs.read_text().splitlines())
        if not all(map(identifier, blocked)):
            raise ValueError('expected one nonempty reference per line')
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            stage = Path(tmp)/'run'
            stage.mkdir()
            with (args.blast or args.hsps).open() as stream:
                run(pairs, parse_hits(stream, bool(args.hsps)), blocked, stage)
            stage.rename(args.output)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

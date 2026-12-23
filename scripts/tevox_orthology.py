#!/usr/bin/env python3
"""Infer TE orthology from two unique flanks linked through a common assembly."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import re
import sys
from typing import NamedTuple

from tevox_chains import ChainMap

VERSION = '0.5.0-alpha.14'
FLANK = 220
MIN_HITS = 50
MAX_INSET = 30
MIN_LENGTH = 60
COMPLEMENT = bytes.maketrans(b'ACGT', b'TGCA')
MASKED = re.compile(b'[^ACGT]')
PRESENT = 'PRESENT_ANNOTATED'
PROJECTED = 'PRESENT_UNANNOTATED'
EMPTY = 'EMPTY_SITE_CONFIRMED'
UNKNOWN = 'UNCALLABLE'
AXES = {
    PRESENT: ('CALLABLE', 'PRESENT', 'MATCHED', 'PRESENCE', 'true'),
    PROJECTED: ('CALLABLE', 'PRESENT', 'MISSING', 'PRESENCE', 'true'),
    EMPTY: ('CALLABLE', 'EMPTY', 'NOT_APPLICABLE', 'EMPTY_SITE', 'true'),
    UNKNOWN: ('UNCALLABLE', 'UNKNOWN', 'UNKNOWN', 'NONE', 'false'),
}


class TE(NamedTuple):
    genome: str
    contig: str
    start: int
    end: int
    name: str
    strand: str
    family: str


class IntervalIndex:
    """Find overlapping annotations, including nested intervals."""
    def __init__(self, entries):
        self.entries = sorted(entries, key=lambda x: x.start)
        self.starts, self.ends = [], []
        high = 0
        for t in self.entries:
            self.starts.append(t.start)
            high = max(high, t.end)
            self.ends.append(high)

    def query(self, lo, hi):
        i = bisect_left(self.ends, lo+1)
        j = bisect_left(self.starts, hi)
        return [v for v in self.entries[i:j] if v.end > lo]


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def sequences(path):
    """Read an assembly, retaining gap calls."""
    genome = {}
    bases = None
    with path.open('rb') as f:
        for row in f:
            if row.startswith(b'>'):
                key = row[1:].split()[0].decode()
                if key in genome:
                    raise ValueError(f'duplicate contig in {path}')
                bases = genome[key] = bytearray()
            elif bases is not None:
                bases.extend(row.strip().upper())
            elif row.strip():
                raise ValueError(f'not a FASTA file: {path}')
    return genome


def read_bed(path, genome, data):
    members = set()
    rows = []
    with path.open(encoding='utf-8-sig') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 7:
                raise ValueError(f'{path}: need BED with ID, strand and family')
            c, a, b, name, _, strand, family = fields[:7]
            a, b = int(a), int(b)
            if (c not in data or not 0 <= a < b <= len(data[c]) or strand not in ('+', '-')
                    or name in members or name in ('', '.') or ',' in name or not family):
                raise ValueError(f'{path}: invalid or duplicate feature {name!r}')
            members.add(name)
            rows.append(TE(genome, c, a, b, name, strand, family))
    return sorted(rows)


def tables(path, columns):
    with path.open(encoding='utf-8-sig') as f:
        reader = csv.DictReader((line for line in f if not line.startswith('#')), delimiter='\t')
        if not set(('genome_id', *columns)) <= set(reader.fieldnames or ()):
            raise ValueError(f'{path}: missing required columns')
        result = {}
        for row in reader:
            g = row['genome_id']
            if g in result or not g or re.search(r"[\s,();:\[\]'\"]", g):
                raise ValueError(f'{path}: invalid or duplicate genome {g!r}')
            result[g] = tuple((path.parent/row[col]).resolve(strict=True) for col in columns)
        return result


def oriented(seq, a, b, strand):
    if strand == '+':
        return seq[a:b]
    return seq[-b:-a].translate(COMPLEMENT)[::-1]


def edit_distance(a, b):
    """Global unit-cost Levenshtein distance via the bit-vector recurrence."""
    if len(a) > len(b):
        a, b = b, a
    if not a:
        return len(b)
    eq = defaultdict(int)
    for i, base in enumerate(a):
        eq[base] |= 1 << i
    score = len(a)
    high = 1 << (score-1)
    pos, neg = ~0, 0
    for base in b:
        match = eq[base]
        union = match | neg
        diff = (((match & pos) + pos) ^ pos) | match
        plus, minus = neg | ~(diff | pos), pos & diff
        if plus & high:
            score += 1
        if minus & high:
            score -= 1
        plus = (plus << 1) | 1
        pos, neg = (minus << 1) | ~(union | plus), plus & union
    return score



def source_window(te, chain):
    """Express both outside flanks in increasing common-reference order."""
    c, a, b = te.contig, te.start, te.end
    if b-a < MIN_LENGTH:
        return 'SHORT_TE'
    seq = SEQS[te.genome][c]
    if a < MIN_HITS or b + MIN_HITS > len(seq):
        return 'SOURCE_EDGE'
    if MASKED.search(seq, a-MIN_HITS, b+MIN_HITS):
        return 'SOURCE_GAP'
    left = chain.to_ref(c, max(0, a-FLANK), a)
    right = chain.to_ref(c, b, min(b+FLANK, len(seq)))
    if not left or not right:
        return 'NO_SOURCE_FLANK'
    pivot = left[-1]
    if (pivot.chain != right[0].chain or pivot.contig != right[0].contig
            or pivot.strand != right[0].strand):
        return 'SOURCE_CHAIN_BREAK'
    rev = pivot.strand == '-'
    if rev:
        left, right, a, b = right[::-1], left[::-1], -b, -a

    def flank(blocks):
        return [(x.lo, x.hi, (-x.end if rev else x.start)-x.lo)
                for x in blocks if x.chain == pivot.chain]

    left, right = flank(left), flank(right)
    if (left[-1][1] > right[0][0] or a-left[-1][1]-left[-1][2] > MAX_INSET
            or right[0][0]+right[0][2]-b > MAX_INSET):
        return 'SOURCE_JUNCTION_UNCERTAIN'
    for blocks in (left, right):
        if (sum(y-x for x, y, _ in blocks) < MIN_HITS
                or blocks[-1][1]-blocks[0][0] > 2000):
            return 'WEAK_SOURCE_ANCHOR'
    return pivot.contig, pivot.strand, a, b, left, right


def compose(flank, target):
    """Intersect ungapped blocks. Both assemblies run in reference direction."""
    parts = []
    i = j = 0
    while i < len(flank) and j < len(target):
        lo, hi, offset = flank[i]
        y = target[j]
        begin, end = max(lo, y.start), min(hi, y.end)
        if end > begin:
            delta = (y.lo if y.strand == '+' else -y.hi) - y.start
            parts.append((begin+offset, end+offset, begin+delta, end+delta, y))
        if hi <= y.end:
            i += 1
        if hi >= y.end:
            j += 1
    return parts


def support(blocks, src, dst, ss, ts):
    hits = same = 0
    for a, b, x, y, _ in blocks:
        p, q = oriented(src, a, b, ss), oriented(dst, x, y, ts)
        if MASKED.search(p) or MASKED.search(q):
            continue
        hits += b-a
        same += sum(i == j for i, j in zip(p, q))
    return hits, same



def project(te, window, target):
    ref, ss, a, b, left, right = window
    chain = MAPS[target]
    far = chain.from_ref(ref, left[0][0], left[-1][1])
    if not far:
        return 'NO_TARGET_ANCHOR'
    l = compose(left, far)
    r = compose(right, chain.from_ref(ref, right[0][0], right[-1][1]))
    if not l or not r:
        return 'NO_TARGET_ANCHOR'
    hit = l[-1][-1]
    if (hit.chain != r[0][-1].chain or hit.strand != r[0][-1].strand
            or hit.contig != r[0][-1].contig):
        return 'TARGET_CHAIN_BREAK'
    chrom, ts = hit.contig, hit.strand
    if chrom not in SEQS[target]:
        return 'MISSING_CONTIG'
    dl, dr = a-l[-1][1], r[0][0]-b
    if max(dl, dr) > MAX_INSET or min(dl, dr) < 0:
        return 'DISTANT_JUNCTION'
    u, v = l[-1][3], r[0][2]
    x, y = u+dl, v-dr
    length = b-a
    span = y-x
    if u > v:
        return 'REVERSED_ANCHORS'
    if abs(span) <= min(12, .10*length) and v-u <= min(40, .30*length):
        kind = 'empty'
    elif .70*length <= span <= 1.30*length:
        kind = 'presence'
    else:
        return 'STRUCTURAL_ALTERNATIVE'
    l = [p for p in l if p[-1].chain == hit.chain]
    r = [p for p in r if p[-1].chain == hit.chain]
    if (u-l[0][2] > 1000 or r[-1][3]-v > 1000
            or min(sum(p[1]-p[0] for p in side) for side in (l, r)) < MIN_HITS):
        return 'WEAK_PAIR_ANCHOR'
    start, end = (x, y) if ts == '+' else (-y, -x)
    src, dst = SEQS[te.genome][te.contig], SEQS[target][chrom]
    if min(start, end) < MIN_HITS or max(start, end)+MIN_HITS > len(dst):
        return 'TARGET_EDGE'
    if MASKED.search(dst, min(start, end)-MIN_HITS, max(start, end)+MIN_HITS):
        return 'TARGET_GAP'
    lh, lm = support(l, src, dst, ss, ts)
    rh, rm = support(r, src, dst, ss, ts)
    if min(lh, rh) < MIN_HITS or lm < .60*lh or rm < .60*rh:
        return 'FLANK_MISMATCH'
    index = INDEX[target].get(chrom)
    strand = '+' if ss == ts else '-'
    name, similarity = '.', '.'
    if kind == 'empty':
        start, end = sorted((start, end))
        if index and index.query(start-1, end+1):
            return 'ANNOTATION_AT_JUNCTION'
    else:
        overlap = index.query(start, end) if index else []
        if overlap:
            aligned = [z for z in overlap
                       if min(end, z.end)-max(start, z.start) >= .7*max(span, z.end-z.start)]
            if len(aligned) != 1:
                return 'AMBIGUOUS_ANNOTATION'
            other = aligned[0]
            if other.family != te.family or (other.strand == te.strand) != (strand == '+'):
                return 'ANNOTATION_CONFLICT'
            name = other.name
        if max(length, span) > 10000:
            return 'LONG_BODY'
        distance = edit_distance(oriented(src, a, b, ss), oriented(dst, x, y, ts))
        if distance > .35*max(length, span):
            return 'BODY_MISMATCH'
        similarity = f'{1-distance/max(length, span):.5f}'
        if name == '.':
            kind = 'unannotated'
    return (target, kind, name, chrom, start, end, strand, ref, left[-1][1], right[0][0],
            dl, dr, lh, lm, rh, rm, similarity)


# The optional process pool shares read-only assembly and chain indexes via fork.
SEQS, MAPS, INDEX = {}, {}, {}
PROBE_HEADER = ('source member target kind target_member contig start end strand reference '
                'ref_left ref_right left_inset right_inset left_hits left_matches '
                'right_hits right_matches body_similarity').split()


def prepare(genomes, seqs, maps):
    global SEQS, MAPS, INDEX
    SEQS, MAPS, INDEX = seqs, maps, {}
    entries = []
    for g in sorted(genomes):
        groups = defaultdict(list)
        for te in read_bed(genomes[g][1], g, SEQS[g]):
            groups[te.contig].append(te)
            entries.append(te)
        INDEX[g] = {c: IntervalIndex(v) for c, v in groups.items()}
    return entries


def scan(te):
    win = source_window(te, MAPS[te.genome])
    if isinstance(win, str):
        return win, []
    return 'ANCHORED', [project(te, win, g) for g in sorted(MAPS) if g != te.genome]


def screen(entries, out, jobs):
    source, targets = Counter(), Counter()
    pool = multiprocessing.get_context('fork').Pool(jobs) if jobs > 1 else None
    results = pool.imap(scan, entries, chunksize=256) if pool else map(scan, entries)
    try:
        with gzip.open(out/'probes.tsv.gz', 'wt', compresslevel=3, newline='') as f:
            writer = csv.writer(f, delimiter='\t', lineterminator='\n')
            writer.writerow(PROBE_HEADER)
            for te, (status, calls) in zip(entries, results):
                source[status] += 1
                for row in calls:
                    if isinstance(row, str):
                        targets[row] += 1
                    else:
                        targets[row[1]] += 1
                        writer.writerow((te.genome, te.name, *row))
    finally:
        if pool:
            pool.close()
            pool.join()
    return dict(sources=source, projections=targets)



def load_calls(path):
    calls = defaultdict(dict)
    with gzip.open(path, 'rt', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            key = r['source'], r['member']
            calls[key][r['target']] = (r['kind'], r['target_member'], r['contig'],
                                       int(r['start']), int(r['end']), r['strand'])
    return calls


def components(features, calls, totals):
    """Reciprocal annotated matches only. No assignment across duplicated slots."""
    neighbors = defaultdict(set)
    for u, hits in calls.items():
        for g, r in hits.items():
            if r[0] != 'presence':
                continue
            v = g, r[1]
            rev = calls.get(v, {}).get(u[0])
            if rev and rev[:2] == ('presence', u[1]) and rev[-1] == r[-1]:
                neighbors[u].add(v)
            else:
                totals['one_way_hits'] += 1
    seen = set()
    for u in features:
        if u in seen:
            continue
        cluster = set()
        stack = [u]
        while stack:
            v = stack.pop()
            if v in cluster:
                continue
            cluster.add(v)
            stack.extend(neighbors.get(v, ()))
        seen.update(cluster)
        if len({v[0] for v in cluster}) < len(cluster):
            totals['ambiguous_components'] += 1
            for v in sorted(cluster):
                yield [v], 'MULTIPLE_COPIES'
        else:
            yield sorted(cluster), ''


def consensus(rows):
    """Only concordant projections may fill an unknown genome at one locus."""
    if not rows:
        return None, 'NO_BILATERAL_EVIDENCE'
    if any(r[0] == 'presence' for r in rows):
        return None, 'UNCONFIRMED_LINK'
    if (len({(r[0], r[2]) for r in rows}) > 1
            or any(max(r[i] for r in rows)-min(r[i] for r in rows) > 20 for i in (3, 4))):
        return None, 'DISCORDANT_PLACEMENTS'
    # Take one original observation nearest to the median pair of endpoints.
    best = min(rows, key=lambda r: (sum(abs(r[i]-q[i]) for i in (3, 4) for q in rows), r))
    return best, 'BILATERAL_CHAIN'


def collisions(placements):
    """Two distinct loci cannot both borrow the same evidence in another sample."""
    tracks = defaultdict(list)
    for key, row in placements.items():
        locus, genome = key
        tracks[genome, row[2]].append((row[3], row[4], locus))
    blocked = set()
    for (genome, _), intervals in tracks.items():
        intervals.sort()
        for i, (a, b, lid) in enumerate(intervals):
            for j in range(i-1, -1, -1):
                x, y, other = intervals[j]
                if a-x > 20:
                    break
                if abs(y-b) <= 20:
                    blocked.update(((lid, genome), (other, genome)))
    return blocked


STATE_HEADER = ('locus_id genome_id state copy_count member_ids contig start end '
                'technical_state biological_state annotation_state claim_type claimable '
                'claimability_reason schema_version').split()


def reconstruct(entries, genomes, out):
    features = {(te.genome, te.name): te for te in entries}
    calls = load_calls(out/'probes.tsv.gz')
    totals, counts = Counter(), Counter()
    groups, placed, rejected = [], {}, {}
    for cluster, warning in components(features, calls, totals):
        locus = len(groups)
        members = dict(cluster)
        groups.append((members, warning))
        if warning:
            continue
        targets = defaultdict(list)
        for u in cluster:
            for genome, row in calls.get(u, {}).items():
                if genome not in members:
                    targets[genome].append(row)
        for genome, rows in targets.items():
            best, reason = consensus(rows)
            if best:
                placed[locus, genome] = best
            else:
                rejected[locus, genome] = reason
    for key in collisions(placed):
        del placed[key]
        rejected[key] = 'COLLIDING_LOCI'
    totals['loci'] = len(groups)
    totals['linked_loci'] = sum(len(m) > 1 for m, _ in groups)
    totals.update(rejected.values())
    patterns = Counter()
    with gzip.open(out/'states.tsv.gz', 'wt', compresslevel=3, newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(STATE_HEADER)
        for i, (members, warning) in enumerate(groups):
            lid = f'ANC{i+1:07d}'
            pattern = ''
            for g in genomes:
                cell = i, g
                ident = members.get(g, '.')
                if g in members:
                    te = features[g, ident]
                    state, reason = PRESENT, 'DIRECT_ANNOTATION_PRESENT'
                    c, a, b = te.contig, te.start, te.end
                elif cell in placed:
                    kind, _, c, a, b, _ = placed[cell]
                    state = EMPTY if kind == 'empty' else PROJECTED
                    reason = 'BILATERAL_CHAIN'
                else:
                    c = a = b = '.'
                    state, reason = UNKNOWN, warning or rejected.get(cell, 'NO_BILATERAL_EVIDENCE')
                counts[state] += 1
                pattern += '?' if state == UNKNOWN else ('0' if state == EMPTY else '1')
                writer.writerow((lid, g, state, int(g in members), ident, c, a, b,
                                 *AXES[state], reason, '1.3.0'))
            patterns[pattern] += 1
    totals['informative_loci'] = sum(n for p, n in patterns.items() if min(p.count('1'), p.count('0')) >= 2)
    return dict(graph=totals, states=counts)



def add_to_graph(entries, genomes, out, native):
    """Preserve all existing graph calls. Fill only single-copy unaligned cells."""
    from itertools import groupby

    calls = load_calls(out/'probes.tsv.gz')
    features = {(t.genome, t.name): t for t in entries}
    added, reserved, seen = {}, {}, set()
    stats = Counter()
    op = gzip.open if native.suffix == '.gz' else open
    with op(native, 'rt', encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f, delimiter='\t')
        head = next(reader, [])
        if len(set(head)) != len(head) or not set(STATE_HEADER) <= set(head):
            raise ValueError('expected original graph v2 states.tsv')
        cols = [head.index(field) for field in STATE_HEADER]
        for lid, block in groupby(reader, lambda row: row[cols[0]]):
            if not lid or lid in seen:
                raise ValueError('states must be grouped by distinct locus IDs')
            seen.add(lid)
            rows, sources, missing = set(), [], set()
            multi = False
            for row in block:
                (_, g, state, copies, ids, contig, start, end, tech, bio, ann, claim,
                 allowed, reason, schema) = (row[i] for i in cols)
                if g in rows or schema != '1.3.0' or len(row) != len(head):
                    raise ValueError(f'{lid}: invalid state row')
                rows.add(g)
                n = int(copies)
                if n < 0 or allowed not in ('true', 'false') or (n == 0 and ids != '.'):
                    raise ValueError(f'{lid}: invalid graph membership')
                if n > 1:
                    multi = True
                if n:
                    labels = ids.split(',')
                    tracks = [col.split(',') for col in (contig, start, end)]
                    if not all(len(col) == n for col in (labels, *tracks)):
                        raise ValueError(f'{lid}: inconsistent annotation list')
                    for member, c, a, b in zip(labels, *tracks):
                        t = features.pop((g, member), None)
                        if not t or (t.contig, t.start, t.end) != (c, int(a), int(b)):
                            raise ValueError(f'{g}/{member}: graph and BED annotations disagree')
                    if state == PRESENT and allowed == 'true':
                        sources.append((g, ids))
                elif allowed == 'true' and state in (EMPTY, PROJECTED):
                    reserved[lid, g] = (state, '.', contig, int(start), int(end))
                elif state == UNKNOWN and allowed == 'false' and reason == 'NO_SPANNING_ALIGNMENT':
                    missing.add(g)
            if rows != set(genomes):
                raise ValueError(f'{lid}: graph genomes differ from manifest')
            if multi:
                continue
            for g in missing:
                votes = [calls[u][g] for u in sources if g in calls.get(u, {})]
                if votes:
                    row, reason = consensus(votes)
                    if row:
                        added[lid, g] = row
                    else:
                        stats[reason] += 1
    if features or not seen:
        raise ValueError('incomplete set of graph members')
    for key in collisions({**added, **reserved}):
        if key in added:
            del added[key]
            stats['COLLIDING_LOCI'] += 1
    counts = Counter()
    with op(native, 'rt', encoding='utf-8-sig', newline='') as f, \
            gzip.open(out/'states.tsv.gz', 'wt', compresslevel=3, newline='') as stream, \
            (out/'changes.tsv').open('w', newline='') as changes:
        reader = csv.reader(f, delimiter='\t')
        if next(reader) != head:
            raise ValueError('graph header changed')
        write = csv.writer(stream, delimiter='\t', lineterminator='\n').writerow
        log = csv.writer(changes, delimiter='\t', lineterminator='\n').writerow
        write(STATE_HEADER)
        log(('locus_id', 'genome_id', 'state', 'contig', 'start', 'end'))
        for row in reader:
            lid, g = row[cols[0]], row[cols[1]]
            if (lid, g) in added:
                kind, _, c, a, b, _ = added[lid, g]
                state = EMPTY if kind == 'empty' else PROJECTED
                stats['added_'+kind] += 1
                write((lid, g, state, 0, '.', c, a, b, *AXES[state], 'BILATERAL_CHAIN', '1.3.0'))
                log((lid, g, state, c, a, b))
            else:
                state = row[cols[2]]
                write([row[i] for i in cols])
            counts[state] += 1
    stats['loci'] = len(seen)
    return dict(graph=stats, states=counts)



def run(args):
    genomes = tables(args.manifest, ('fasta', 'te_annotation'))
    chains = tables(args.chains, ('path',))
    out = args.output.resolve()
    if len(genomes) < 2 or set(genomes) != set(chains):
        raise ValueError('need matching genomes and chains for at least two assemblies')
    if args.jobs < 1 or (args.jobs > 1 and 'fork' not in multiprocessing.get_all_start_methods()):
        raise ValueError('use a positive job count, multiple jobs require fork')
    if out.exists():
        raise ValueError('expected a fresh output directory')
    inputs = [args.manifest, args.chains]
    if args.states:
        inputs.append(args.states)
    for g in genomes:
        inputs.extend([*genomes[g], *chains[g]])
    hashes = {str(p.resolve()): digest(p) for p in inputs}
    maps, seqs, sizes = {}, {}, {}
    for g in sorted(genomes):
        seqs[g] = sequences(genomes[g][0])
        maps[g] = chain = ChainMap(chains[g][0], distinct_records=True)
        for name, size in chain.ref_sizes.items():
            if sizes.setdefault(name, size) != size:
                raise ValueError(f'different reference sizes at {name}')
        shared = chain.sample_sizes.keys() & seqs[g].keys()
        if not shared or any(len(seqs[g][k]) != chain.sample_sizes[k] for k in shared):
            raise ValueError(f'chain and FASTA lengths disagree for {g}')
    entries = prepare(genomes, seqs, maps)
    if not entries:
        raise ValueError('no source annotations')
    out.mkdir(parents=True)
    report = screen(entries, out, args.jobs)
    SEQS.clear()
    MAPS.clear()
    INDEX.clear()
    del chain
    if args.states:
        report.update(add_to_graph(entries, sorted(genomes), out, args.states))
    else:
        report.update(reconstruct(entries, sorted(genomes), out))
    if any(digest(Path(p)) != h for p, h in hashes.items()):
        raise ValueError('input changed during orthology inference')
    report.update(version=VERSION, genomes=sorted(genomes), annotations=len(entries),
                  input_sha256=hashes, mode='extend' if args.states else 'chains',
                  parameters=dict(flank=FLANK, min_hits=MIN_HITS, max_inset=MAX_INSET,
                                  min_length=MIN_LENGTH),
                  output_sha256={p.name: digest(p) for p in out.iterdir()})
    (out/'run.json').write_text(json.dumps(report, sort_keys=True, indent=2)+'\n')
    print(f"{report['graph']['loci']} loci in {out/'states.tsv.gz'}")


def main():
    p = argparse.ArgumentParser(prog='tevox-orthology', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    p.add_argument('--manifest', type=Path, required=True, help='genome manifest with BED8 annotations')
    p.add_argument('--chains', type=Path, required=True, help='genome_id, path to common-to-sample chain')
    p.add_argument('--states', type=Path, help='fill missing placements in an existing v2 graph')
    p.add_argument('--jobs', type=int, default=1, help='workers sharing assemblies via fork')
    p.add_argument('--output', type=Path, required=True, help='new directory')
    try:
        run(p.parse_args())
    except (OSError, ValueError, KeyError, IndexError, EOFError) as e:
        p.error(str(e))


if __name__ == '__main__':
    main()

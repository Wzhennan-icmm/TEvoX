#!/usr/bin/env python3
"""Prepare locus-restricted, direct genomic alignments for distant TE comparisons."""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import groupby
import json
from pathlib import Path
import re
import subprocess
import sys

VERSION = '0.5.0-alpha.16'
WINDOW = 2000
FLANK = 100
OPTIONS = ('-k12 -w5 -n3 -m32 -s65 -A2 -B3 -O5,25 -E2,1 -g3000 -r2000 '
           '-z1200,200 -p0.5 -N10 -c --eqx').split()
CIGAR = re.compile(r'([1-9][0-9]*)([=XID])')
HEADER = ('source source_contig source_start source_end target target_contig target_start '
          'target_end strand member_id locus_id query kind mapq left_hits left_matches '
          'right_hits right_matches body_hits body_matches residual reason').split()


@dataclass(frozen=True)
class Query:
    source: str
    contig: str
    start: int
    end: int
    member: str
    locus: str


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def manifest(path):
    genomes = {}
    with path.open(encoding='utf-8-sig', newline='') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(('#', 'genome_id\t')):
                continue
            row = line.split('\t')
            if len(row) not in (3, 4):
                raise ValueError('expected three or four columns in genome manifest')
            name = row[0]
            if not name or name in genomes:
                raise ValueError('missing or duplicate genome ID')
            genomes[name] = tuple((path.parent / value).resolve() for value in row[1:3])
    if len(genomes) < 2:
        raise ValueError('expected at least two genomes')
    return genomes


def collect(path, genomes, targets, scope):
    """Never reinterpret an assembly gap, conflict or existing call."""
    result = {g: [] for g in targets}
    seen = set()
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8-sig', newline='') as f:
        rows = csv.DictReader(f, delimiter='\t')
        for locus, block in groupby(rows, lambda r: r['locus_id']):
            if not locus or locus in seen:
                raise ValueError('expected a native TEvoX states.tsv grouped by locus')
            seen.add(locus)
            block = list(block)
            if (len(block) != len(genomes) or {r['genome_id'] for r in block} != set(genomes)
                    or any(r['schema_version'] != '1.3.0' for r in block)):
                raise ValueError(f'{locus}: expected a complete v2 state table for this manifest')
            if any(int(r['copy_count']) > 1 for r in block):
                continue
            if scope == 'polymorphic' and not any(r['state'] == 'EMPTY_SITE_CONFIRMED'
                    and r['claimable'] == 'true' for r in block):
                continue
            for row in block:
                target = row['genome_id']
                if (target not in result or row['state'] != 'UNCALLABLE'
                        or row['claimable'] != 'false'
                        or row['claimability_reason'] != 'NO_SPANNING_ALIGNMENT'):
                    continue
                for r in block:
                    if (r['state'] == 'PRESENT_ANNOTATED' and r['copy_count'] == '1'
                            and r['claimable'] == 'true' and r['member_ids'] not in ('', '.')):
                        result[target].append(Query(r['genome_id'], r['contig'], int(r['start']),
                                                    int(r['end']), r['member_ids'], locus))
    if not seen:
        raise ValueError('empty state table')
    return result


def sequences(path):
    """Read one assembly at a time, retaining gap calls."""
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


def write_queries(out, genomes, jobs, ordinal):
    pending = {target: {} for target in jobs}
    by_source = defaultdict(list)
    for target, queries in jobs.items():
        seen = set()
        for q in queries:
            if (q.source, q.member) in seen:
                raise ValueError('source member belongs to multiple loci')
            seen.add((q.source, q.member))
            by_source[q.source].append((target, q))
    skipped = Counter()
    for source, group in by_source.items():
        genome = sequences(genomes[source][0])
        for target, items in groupby(group, lambda item: item[0]):
            with (out / (ordinal[target] + '.fa')).open('ab') as f:
                for _, q in items:
                    seq = genome[q.contig]
                    if not 0 <= q.start < q.end <= len(seq):
                        raise ValueError('source TE coordinates outside FASTA')
                    lo, hi = max(0, q.start-WINDOW), min(len(seq), q.end+WINDOW)
                    if min(q.start-lo, hi-q.end) < 2*FLANK:
                        skipped['SOURCE_EDGE'] += 1
                        continue
                    if re.search(b'[^ACGT]', seq[q.start-FLANK:q.end+FLANK]):
                        skipped['SOURCE_GAP'] += 1
                        continue
                    name = f'q{len(pending[target])+1}'
                    pending[target][name] = (q, lo, hi, len(seq))
                    f.write(('>' + name + '\n').encode() + seq[lo:hi] + b'\n')
        del genome
    return pending, skipped


def align(out, fasta, tag, tool, threads):
    cmd = [tool, *OPTIONS, '-t', str(threads), str(fasta), str(out/(tag+'.fa'))]
    path = out / (tag+'.raw.paf')
    with path.open('wb') as paf, (out/(tag+'.log')).open('wb') as log:
        subprocess.run(cmd, stdout=paf, stderr=log, check=True)
    with (out/(tag+'.log')).open(errors='replace') as log:
        if sum('mm_idx_stat] kmer size:' in line for line in log) > 1:
            raise ValueError('multi-part minimap2 index cannot establish unique placements')
    return path


def measurements(row, a, b):
    """Walk cg in target order. Count D at either junction as residual sequence."""
    reverse = row[4] == '-'
    x, end = int(row[2]), int(row[3])
    if reverse:
        n = int(row[1])
        x, end, a, b = n-end, n-x, n-b, n-a
    t = int(row[7])
    intervals = ((a-FLANK, a), (a, b), (b, b+FLANK))
    hits, matches = [0]*3, [0]*3
    longest = residual = pos = 0
    start = stop = None
    cg = next((v[5:] for v in row[12:] if v.startswith('cg:Z:')), '')
    for part in CIGAR.finditer(cg):
        if part.start() != pos:
            raise ValueError('expected EQX genomic CIGAR')
        pos = part.end()
        length, op = int(part[1]), part[2]
        if op == 'D':
            if a <= x <= b:
                residual += length
            t += length
            continue
        nx = x + length
        if x <= a < nx:
            start = t if op == 'I' else t+a-x
        if x < b <= nx:
            stop = t if op == 'I' else t+b-x
        if nx > a-FLANK and x < b+FLANK:
            for i, (lo, hi) in enumerate(intervals):
                overlap = max(0, min(nx, hi) - max(x, lo))
                if op != 'I':
                    hits[i] += overlap
                    matches[i] += overlap if op == '=' else 0
                elif i == 1:
                    longest = max(longest, overlap)
        x = nx
        if op != 'I':
            t += length
    if not cg or pos != len(cg) or x != end or t != int(row[8]) or start is None or stop is None:
        raise ValueError('inconsistent minimap2 EQX path')
    if reverse:
        hits.reverse()
        matches.reverse()
    return start, stop, hits, matches, longest, residual + hits[1]


def assess(name, info, target, rows, genome):
    q, lo, hi, size = info
    a, b = q.start-lo, q.end-lo
    report = dict(source=q.source, source_contig=q.contig, source_start=q.start,
                  source_end=q.end, target=target, member_id=q.member, locus_id=q.locus,
                  query=name, reason='NO_BILATERAL_HIT')
    hits = []
    for r in rows:
        if int(r[1]) != hi-lo or int(r[6]) != len(genome[r[5]]) or r[4] not in ('+', '-'):
            raise ValueError('alignment and assembly disagree')
        if int(r[2]) <= a-FLANK and int(r[3]) >= b+FLANK:
            score = next(int(tag[5:]) for tag in r[12:] if tag.startswith('AS:i:'))
            hits.append((score, r))
    if not hits:
        return report, None
    hits.sort(key=lambda v: -v[0])
    best, r = hits[0]
    mapq = int(r[11])
    start, end, aligned, same, longest, residue = measurements(r, a, b)
    length = b-a
    report.update(target_contig=r[5], target_start=start, target_end=end, strand=r[4],
                  mapq=mapq, left_hits=aligned[0], right_hits=aligned[2], body_hits=aligned[1],
                  left_matches=same[0], right_matches=same[2], body_matches=same[1],
                  residual=residue)
    seq = genome[r[5]]
    if len(hits) > 1 and hits[1][0] >= 0.8*best:
        report['reason'] = 'COMPETING_PLACEMENT'
    elif mapq < 20 or mapq == 255 or 'tp:A:P' not in r:
        report['reason'] = 'LOW_MAPPING_CONFIDENCE'
    elif min(a-int(r[2]), int(r[3])-b) < 2*FLANK:
        report['reason'] = 'SHORT_CONTEXT'
    elif any(aligned[i] < 65 or same[i] < .60*aligned[i] for i in (0, 2)):
        report['reason'] = 'WEAK_FLANK'
    elif start < FLANK or end+FLANK > len(seq) or re.search(b'[^ACGT]', seq[start-FLANK:end+FLANK]):
        report['reason'] = 'TARGET_GAP_OR_EDGE'
    elif longest >= .90*length and residue <= min(10, .10*length):
        report.update(reason='PASS', kind='empty')
    elif (aligned[1] >= .80*length and same[1] >= .65*(length+residue-aligned[1])
          and .70*length <= end-start <= 1.30*length):
        report.update(reason='PASS', kind='presence')
    else:
        report['reason'] = 'UNRESOLVED_BODY'
    if report['reason'] != 'PASS':
        return report, None
    # Translate to the original contig. Keep the original CIGAR, orientation and MAPQ.
    field = [q.contig, str(size), str(lo+int(r[2])), str(lo+int(r[3]))]
    return report, '\t'.join(field + r[4:] + ['qt:Z:' + q.member]) + '\n'


def reconcile(records):
    """Different source assemblies may give incompatible placements."""
    by_locus, by_contig = defaultdict(list), defaultdict(list)
    for record, paf in records:
        if paf is not None:
            by_locus[record['locus_id']].append(record)
            by_contig[record['target_contig']].append(record)
    for group in by_locus.values():
        if (len({(r['kind'], r['target_contig']) for r in group}) > 1
                or any(max(r[k] for r in group)-min(r[k] for r in group) > 20
                       for k in ('target_start', 'target_end'))):
            for r in group:
                r['reason'] = 'LOCUS_CONFLICT'
    # With fragmented or redundant assemblies two independent TE identifiers
    # can project to the same breakpoint with a few bases of alignment drift.
    blocked = set()
    for group in by_contig.values():
        group.sort(key=lambda r: r['target_start'])
        for i, row in enumerate(group):
            for j in range(i-1, -1, -1):
                other = group[j]
                if row['target_start'] - other['target_start'] > 20:
                    break
                if (row['locus_id'] != other['locus_id']
                        and abs(row['target_end'] - other['target_end']) <= 20):
                    blocked.update((row['locus_id'], other['locus_id']))
    for locus in blocked:
        for r in by_locus[locus]:
            r['reason'] = 'COLLIDING_LOCI'


def screen(pending, target, raw_path, fasta):
    # A single minimap2 index emits all hits for one query together. Never
    # compare part-local MAPQ scores or keep all secondary alignments in RAM.
    genome = sequences(fasta)
    records = {}
    with raw_path.open() as f:
        rows = (line.rstrip('\n').split('\t') for line in f)
        for name, block in groupby(rows, lambda row: row[0]):
            hits = list(block)
            if name not in pending or name in records or any(len(row) < 13 for row in hits):
                raise ValueError('unexpected or non-contiguous minimap2 output')
            records[name] = assess(name, pending[name], target, hits, genome)
    ordered = [records[name] if name in records else assess(name, info, target, [], genome)
               for name, info in pending.items()]
    reconcile(ordered)
    return ordered


def read_alignments(path, genomes):
    rows = []
    with path.open(encoding='utf-8-sig') as f:
        for line in f:
            if line.startswith(('#', 'query_id\t')) or not line.strip():
                continue
            row = line.strip().split('\t')
            if len(row) == 3:
                row.insert(2, 'paf')
            if (len(row) != 4 or row[0] not in genomes or row[1] not in genomes
                    or row[0] == row[1] or row[2].lower() not in
                    ('paf', 'delta', 'mummer-delta', 'mummer_delta')):
                raise ValueError('expected original genomic alignment table without te-paf')
            row[-1] = str((path.parent / row[-1]).resolve(strict=True))
            rows.append(row)
    if not rows:
        raise ValueError('empty alignment manifest')
    return rows


def provenance(args, genomes, rows):
    inputs = [args.manifest, args.alignments, args.states]
    for fasta, annotation in genomes.values():
        inputs.extend([fasta, annotation])
    inputs.extend(Path(row[-1]) for row in rows)
    hashes = {str(p.resolve()): digest(p) for p in inputs}
    # When native run metadata is available verify the actual assemblies, TE
    # annotations and alignment files too. Never load a user-supplied path from JSON.
    name = args.states.name
    suffix = 'states.tsv.gz' if name.endswith('.gz') else 'states.tsv'
    metadata = args.states.with_name(name[:-len(suffix)]+'run.json')
    checked = False
    if name.endswith(suffix) and metadata.is_file():
        with metadata.open() as f:
            run = json.load(f)
        if run['config']['inference'] != 'v2':
            raise ValueError('expected a v2 input run')
        expected = sorted(v['sha256'] for v in run['input_files'] if v['role'] in
                          ('assembly', 'te_annotation', 'genome_manifest', 'alignment_manifest',
                           'alignment', 'mummer_delta'))
        actual = sorted(hashes[str(p.resolve())] for p in inputs if p != args.states)
        if expected != actual:
            raise ValueError('inputs differ from states run.json')
        checked = True
    return hashes, checked


def run(args):
    out = args.output.resolve()
    if out.exists():
        raise ValueError('output directory must be new')
    genomes = manifest(args.manifest)
    targets = sorted(set(args.target or genomes))
    if set(targets) - set(genomes):
        raise ValueError('target missing from manifest')
    if args.threads < 1:
        raise ValueError('threads must be positive')
    ordinal = {g: f'g{i:04d}' for i, g in enumerate(genomes, 1)}
    alignments = read_alignments(args.alignments, genomes)
    hashes, verified = provenance(args, genomes, alignments)
    jobs = collect(args.states, genomes, targets, args.scope)
    out.mkdir(parents=True)
    pending, skipped = write_queries(out, genomes, jobs, ordinal)
    reasons, types = Counter(), Counter()
    software = None
    with (out/'audit.tsv').open('w', newline='') as f, (out/'candidates.tsv').open('w', newline='') as c:
        audit, passed = (csv.DictWriter(stream, fieldnames=HEADER, delimiter='\t', lineterminator='\n')
                         for stream in (f, c))
        audit.writeheader()
        passed.writeheader()
        for t, probes in pending.items():
            if not probes:
                continue
            if software is None:
                software = subprocess.check_output([args.minimap2, '--version'], text=True).strip()
            raw = align(out, genomes[t][0], ordinal[t], args.minimap2, args.threads)
            pairs = defaultdict(list)
            for r, line in screen(probes, t, raw, genomes[t][0]):
                audit.writerow(r)
                reasons[r['reason']] += 1
                if r['reason'] == 'PASS':
                    passed.writerow(r)
                    types[r['kind']] += 1
                    pairs[r['source']].append(line)
            for source, lines in sorted(pairs.items()):
                path = out / (ordinal[source] + '-' + ordinal[t] + '.te.paf')
                path.write_text(''.join(lines))
                alignments.append([source, t, 'te-paf', path.name])
            (out/(ordinal[t]+'.fa')).unlink()
    with (out/'alignments.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE)
        writer.writerow(['query_id', 'target_id', 'format', 'path'])
        writer.writerows(alignments)
    summary = dict(version=VERSION, scope=args.scope, targets=targets, file_ids=ordinal,
                   minimap2=software, options=OPTIONS, window=WINDOW, flank=FLANK,
                   queries={k: len(v) for k, v in pending.items()}, source_skipped=skipped,
                   audit=reasons, candidates=types, input_sha256=hashes, run_inputs_checked=verified)
    (out/'summary.json').write_text(json.dumps(summary, sort_keys=True, indent=2)+'\n')
    print(f"{reasons['PASS']} of {sum(reasons.values())} probes retained in {out/'alignments.tsv'}")


def main():
    p = argparse.ArgumentParser(prog='tevox-distant', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    p.add_argument('--manifest', type=Path, required=True, help='original genomes.tsv')
    p.add_argument('--alignments', type=Path, required=True, help='original PAF/delta manifest')
    p.add_argument('--states', type=Path, required=True, help='v2 states.tsv[.gz] from this run')
    p.add_argument('--target', action='append', help='target genome ID (repeatable, default all)')
    p.add_argument('--scope', choices=('missing', 'polymorphic'), default='missing',
                   help='polymorphic requires a confirmed empty site in another genome')
    p.add_argument('--output', type=Path, required=True, help='new directory')
    p.add_argument('--minimap2', default='minimap2', help='path to minimap2 (tested with 2.30)')
    p.add_argument('--threads', type=int, default=2)
    try:
        run(p.parse_args())
    except (OSError, ValueError, IndexError, KeyError, StopIteration, subprocess.SubprocessError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()

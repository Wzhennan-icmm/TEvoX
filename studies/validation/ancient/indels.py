#!/usr/bin/env python3
"""Discover untyped shared length variants symmetrically, without a tree."""
import argparse
import bisect
import csv
import itertools
import json
import math
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median_low

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
from tevox_orthology import edit_distance

TAXA = ('dm6', 'droAna2', 'droEre1', 'droSec1', 'droSim1', 'droYak2')


def rows(path):
    with path.open() as f:
        yield from csv.reader(f, delimiter='\t')


def fasta(path):
    genome = {}
    with path.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                name = line.split()[0][1:].decode()
                if name in genome:
                    raise ValueError('duplicate contig')
                seq = genome[name] = bytearray()
            else:
                seq.extend(line.strip().upper())
    return genome


def complex_dna(seq):
    if len(seq) < 60 or set(seq) - set(b'ACGT') or max(Counter(seq).values()) > 0.65*len(seq):
        return False
    n = len(seq)-2
    counts = Counter(seq[i:i+3] for i in range(n))
    return len(counts) >= 22 and sum(k*math.log2(n/k) for k in counts.values()) > 3.95*n


def components(edges, short=False):
    """Join observations on either allele, then check diameters separately."""
    parent = list(range(len(edges)))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    coords = defaultdict(list)
    for i, (body, cut, strand) in enumerate(edges):
        for g, c, a, b in (body, cut):
            coords[g, c, a == b].append((a, b, i))
    for (_, _, joined), items in coords.items():
        delta = 3 if short else (12 if joined else 20)
        items.sort()
        for j, (x, y, i) in enumerate(items):
            for k in range(j-1, -1, -1):
                a, b, other = items[k]
                if x-a > delta:
                    break
                if abs(y-b) <= delta:
                    parent[root(i)] = root(other)
    groups = defaultdict(list)
    for i, edge in enumerate(edges):
        groups[root(i)].append(edge)
    return groups.values()


def resolve(edges, short=False):
    """Require the complete bipartite graph with one consistent frame."""
    seen = defaultdict(list)
    signs = {}
    longs, cuts = set(), set()
    for u, v, strand in edges:
        longs.add(u[0])
        cuts.add(v[0])
        signs[u[0], v[0]] = strand
        for point in (u, v):
            seen[point[0]].append(point)
    if min(len(longs), len(cuts)) < 2 or longs & cuts:
        return
    if len(signs) != len(edges) or len(signs) != len(longs)*len(cuts):
        return
    g, h = min(longs), min(cuts)
    flips = {j: signs[g, j] for j in cuts}
    flips.update({i: signs[i, h] ^ flips[h] for i in longs})
    if any(flips[i] ^ flips[j] != sign for (i, j), sign in signs.items()):
        return
    calls = {}
    lengths = []
    for genome, points in sorted(seen.items()):
        _, contigs, starts, ends = zip(*points)
        tolerance = 3 if short else (12 if genome in cuts else 20)
        if len(set(contigs)) != 1 or any(max(v)-min(v) > tolerance for v in (starts, ends)):
            return
        if genome in longs:
            lengths.extend(b-a for _, _, a, b in points)
        calls[genome] = (genome, contigs[0], median_low(starts), median_low(ends))
    if min(lengths) < 0.8*max(lengths) or max(lengths) > 5000:
        return
    return calls, flips


def masks(folder):
    # Prefix maxima detect even a very long nested interval.
    intervals = defaultdict(list)
    for g in TAXA:
        for chrom, x, y, *_ in rows(folder/(g+'.bed')):
            intervals[g, chrom].append((int(x), int(y)))
    index = {}
    for key, positions in intervals.items():
        starts, ends = zip(*sorted(positions))
        index[key] = starts, list(itertools.accumulate(ends, max))

    def hit(g, chrom, a, b):
        if a == b:
            a, b = a-1, b+1
        starts, ends = index.get((g, chrom), ([], []))
        i = bisect.bisect_left(starts, b)
        return i > 0 and ends[i-1] > a
    return hit


def candidates(paths, gaps, counters):
    edges = []
    for g, c, a, b, h, d, z, s, mq in rows(gaps):
        if g == h or g not in TAXA or h not in TAXA or s not in ('+', '-') or not 40 <= int(mq) < 255:
            raise ValueError('invalid gap')
        if paths.short and int(b)-int(a) >= 80:
            continue
        edges.append(((g, c, int(a), int(b)), (h, d, int(z), int(z)), s == '-'))
    counters['gap_edges'] = len(edges)
    masked = masks(paths.merged)
    genome = {t: fasta(paths.genomes/(t+'.fa')) for t in TAXA}
    for i, group in enumerate(components(edges, paths.short), 1):
        counters['components'] += 1
        result = resolve(group, paths.short)
        if result is None:
            continue
        calls, flips = result
        counters['complete'] += 1
        pad = 20 if paths.short else 0
        if any(masked(g, c, a-pad, b+pad) for edge in group for g,c,a,b in edge[:2]):
            continue
        counters['unannotated'] += 1
        bodies = {}
        for g, c, a, b in calls.values():
            dna = genome[g][c]
            if (a < 120 or b+120 > len(dna) or
                    not all(complex_dna(bytes(x)) for x in (dna[a-120:a], dna[b:b+120]))):
                break
            if b > a:
                body = bytes(dna[a:b])
                if not (short_body(dna, a, b) if paths.short else complex_dna(body)):
                    break
                if flips[g]:
                    body = body.translate(bytes.maketrans(b'ACGT', b'TGCA'))[::-1]
                bodies[g] = body
        else:
            counters['complex'] += 1
            distances = [edit_distance(a, b)/max(len(a), len(b))
                         for a, b in itertools.combinations(bodies.values(), 2)]
            if max(distances) <= .25:
                counters['homologous'] += 1
                yield ('S' if paths.short else 'G')+f'{i:06d}', calls, flips, bodies, 1-max(distances)


def run(args):
    out = args.output
    out.mkdir(parents=True)
    counters = Counter()
    with (out/'gaps.tsv').open('w') as f:
        subprocess.run([args.scanner, args.genomes, '10' if args.short else '80'], stdout=f, check=True)
    data = list(candidates(args, out/'gaps.tsv', counters))
    checks = defaultdict(list)
    with (out/'checks.tsv').open('w') as f:
        for key, calls, flips, bodies, identity in data:
            for i, j in itertools.combinations(calls, 2):
                if (i in bodies) == (j in bodies):
                    tag = '.'.join([key, i, j])
                    checks[key].append(tag)
                    print(tag, *calls[i], *calls[j], '-' if flips[i] != flips[j] else '+', sep='\t', file=f)
    with (out/'verified.tsv').open('w') as f:
        subprocess.run([args.scanner, args.genomes, '80', out/'checks.tsv'], stdout=f, check=True)
    verified = Counter(r[0] for r in rows(out/'verified.tsv'))
    passing = {}
    with (out/'queries.fa').open('wb') as f:
        for key, calls, flips, bodies, identity in data:
            if all(verified[x] == 1 for x in checks[key]):
                passing[key] = calls, flips, identity
                for g, seq in bodies.items():
                    f.write(f'>{key}.{g}\n'.encode()+seq+b'\n')
    counters['colocated'] = len(passing)
    if not passing:
        raise ValueError('no colocated variants')
    exclude = defaultdict(set)
    for db, name in ((args.bodies, 'bodies'), (args.library, 'library')):
        hits = out/(name+'.tsv')
        subprocess.run(['blastn', '-query', out/'queries.fa', '-db', db, '-task', 'blastn',
                        '-word_size', '7', '-evalue', '1e-8', '-dust', 'no', '-num_threads', '2',
                        '-max_target_seqs', '20', '-outfmt', '6 qseqid sseqid qlen qstart qend pident length evalue bitscore',
                        '-out', hits], check=True)
        for r in rows(hits):
            exclude[r[0].split('.')[0]].add(name)
    counters['retained'] = len(passing)-len(exclude)
    with (out/'calls.tsv').open('w') as f:
        print('locus_id', 'genome_id', 'contig', 'start', 'end', 'strand', 'min_identity', 'mask', sep='\t', file=f)
        for key, (calls, flips, identity) in passing.items():
            for g, point in calls.items():
                print(key, *point, '-' if flips[g] else '+', f'{identity:.5f}',
                      ','.join(sorted(exclude[key])) or '.', sep='\t', file=f)
    (out/'flow.json').write_text(json.dumps(counters, indent=2)+'\n')
    print(counters)


def short_body(dna, a, b):
    seq = bytes(dna[a:b])
    n = b-a
    if not 10 <= n < 80 or set(seq)-set(b'ACGT') or max(Counter(seq).values()) > 0.6*n:
        return False
    triplets = Counter(seq[i:i+3] for i in range(n-2))
    entropy = sum(k*math.log2((n-2)/k) for k in triplets.values())/(n-2)
    if len(triplets) < min(22, .65*(n-2)) or entropy <= min(3.95, .85*math.log2(n-2)):
        return False
    return all(edit_distance(seq, bytes(x)) > 0.20*n for x in (dna[a-n:a], dna[b:b+n]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('scanner', 'genomes', 'merged', 'bodies', 'library', 'output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    parser.add_argument("--short", action="store_true")
    run(parser.parse_args())

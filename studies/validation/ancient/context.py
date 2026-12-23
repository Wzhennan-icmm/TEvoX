#!/usr/bin/env python3
"""Estimate off-locus similarity of short fly intervals against matched controls."""
import argparse
import csv
import gzip
import hashlib
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

REFERENCES = Path(__file__).resolve().parents[1]/'references'
sys.path.insert(0, str(REFERENCES))
from gypsy import REGIONS
from polarity import records, read_fasta, SOURCE, WIDTH

LOCI = ('P03', 'P07', 'P09', 'P10')
RELATIVES = ('santomea', 'teissieri', 'orena')
RADIUS = 50000
FIELDS = 'qseqid sseqid qstart qend sstart send pident length bitscore evalue'
OPTIONS = ('-task blastn -word_size 8 -dust yes -soft_masking true -reward 2 -penalty -3 '
           '-gapopen 5 -gapextend 2 -evalue 1 -max_target_seqs 500 -num_threads 1').split()


def shuffled(seq, rng):
    """Construct one Euler trail in the directed multigraph of dinucleotides."""
    edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    for ends in edges.values():
        rng.shuffle(ends)
    stack, rev = [seq[0]], []
    while stack:
        ends = edges[stack[-1]]
        if ends:
            stack.append(ends.pop())
        else:
            rev.append(stack.pop())
    return ''.join(reversed(rev))


def write(path, fields, rows):
    with path.open('x') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def queries(fly, dest, reps):
    hashes, windows = [], {}
    with (dest/'queries.fa').open('x') as f:
        for side, spec in SOURCE.items():
            genome = read_fasta(fly/(spec+'.fa'))
            for lid, row in records(REFERENCES/'priority.tsv'):
                if lid not in LOCI:
                    continue
                chrom, a, b = (row[side+'_'+k] for k in ('contig', 'start', 'end'))
                a, b = int(a), int(b)
                name = lid+'_'+side
                seq = genome[chrom][a:b].decode()
                if (set(seq)-set('ACGT') or a < RADIUS or b+RADIUS > len(genome[chrom])
                        or len(seq) < 48):
                    raise ValueError(name)
                windows[name] = (genome[chrom][a-RADIUS:b+RADIUS].decode(), len(seq))
                rng = random.Random('tevox.context.'+name)
                hashes.append([name, len(seq), hashlib.sha256(seq.encode()).hexdigest()])
                for i in range(reps+1):
                    s = shuffled(seq, rng) if i else seq
                    print('>'+name+'_'+str(i), s, sep='\n', file=f)
            del genome
    write(dest/'queries.tsv', 'source length sha256', hashes)
    return windows


def assemblies(genomes, relatives):
    for _, assembly, _, _, _, _ in REGIONS:
        if assembly.startswith('GC'):
            fasta, = genomes.glob(assembly+'*.fa')
            yield assembly, fasta
    for name in RELATIVES:
        yield name, relatives/(name+'.fa.gz')


def search(args, dest):
    windows = queries(args.fly, dest, args.reps)
    for name, fasta in assemblies(args.genomes, args.relatives):
        print(name, flush=True)
        with tempfile.TemporaryDirectory(dir=dest) as tmp:
            db = str(Path(tmp)/'db')
            command = ['makeblastdb', '-dbtype', 'nucl', '-blastdb_version', '4',
                       '-title', name, '-out', db, '-in', '-']
            reader = gzip.open if fasta.suffix == '.gz' else open
            with reader(fasta, 'rb') as src, subprocess.Popen(
                    command, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL) as proc:
                with proc.stdin:
                    shutil.copyfileobj(src, proc.stdin)
                if proc.wait():
                    raise RuntimeError(name)
            subprocess.run(['blastn', '-db', db, '-query', str(dest/'queries.fa'),
                            '-outfmt', '6 '+FIELDS, '-out', str(dest/(name+'.tsv'))]+OPTIONS,
                           check=True)
    return windows


def microhomology(seq, a, b):
    """Exact equivalent breakpoint shifts, with an upper bound of 24 nt per end."""
    left = right = 0
    while left < 24 and seq[a-left-1] == seq[b-left-1]:
        left += 1
    while right < 24 and seq[a+right] == seq[b+right]:
        right += 1
    return left, right


def revcomp(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def junction(seq, a, b):
    left, right = microhomology(seq, a, b)
    # Candidate repeated target [a-i,a+j) duplicated at [b-i,b+j).
    # Try all compatible trims rather than assuming a fixed TSD length.
    inverted, joint = 0, 0
    for i in range(left+1):
        for j in range(right+1):
            rc = revcomp(seq[b-i-24:b-i])
            k = 0
            while k < min(24, (b-i-a-j)//2) and seq[a+j+k] == rc[k]:
                k += 1
            inverted = max(inverted, k)
            if i+j >= 2:
                joint = max(joint, k)
    return left, right, inverted, joint


def duplication(seq, a, b):
    """Longest exact local match to either exterior flank on either strand."""
    flanks = seq[a-1000:a]+'|'+seq[b:b+1000]
    both = flanks+'|'+revcomp(flanks)
    longest = 0
    for i in range(a, b):
        while i+longest < b and seq[i:i+longest+1] in both:
            longest += 1
    return longest


def tandem(seq):
    """Longest exact tandem run of period 1 to 6 bp with at least two copies."""
    best = 0
    for period in range(1,7):
        run = 0
        for i in range(period,len(seq)):
            run = run+1 if seq[i] == seq[i-period] else 0
            if run >= period:
                best = max(best,run+period)
    return best


def matched_local(seq, width, key):
    """99 non-overlapping nearby intervals, nearest in GC count, at least 1 kb away."""
    gc = lambda s: s.count('C')+s.count('G')
    original = gc(seq[RADIUS:RADIUS+width])
    starts = list(range(1000, RADIUS-999-width, width))
    starts += list(range(RADIUS+width+1000, len(seq)-999-width, width))
    starts = [i for i in starts if 'N' not in seq[i-1000:i+width+1000]]
    random.Random(key).shuffle(starts)
    starts.sort(key=lambda i: abs(gc(seq[i:i+width])-original))
    if len(starts) < 99:
        raise ValueError('not enough local controls for '+key)
    return starts[:99]


def structure(pairs, windows, dest):
    with pairs.open() as f:
        index = {r[0]:r for r in csv.reader(f, delimiter='\t')}
    boundaries, summary = [], []
    for lid, row in records(REFERENCES/'priority.tsv'):
        if lid not in LOCI:
            continue
        for side, spec in SOURCE.items():
            key = lid+'_'+side
            seq, width = windows[key]
            start, end = int(row[side+'_start']), int(row[side+'_end'])
            variants = set()
            for pair in row['pairs'].split(','):
                record = index[pair]
                offset, = [j for j in (5,12) if record[j] == spec]
                if record[offset+1] != row[side+'_contig']:
                    raise ValueError(pair)
                a, b = int(record[offset+2]), int(record[offset+3])
                variants.add((a-start, b-end))
                metrics = junction(seq, RADIUS+a-start, RADIUS+b-start)
                boundaries.append([key, pair, record[1], a-start, b-end, *metrics])
            def measure(i):
                intervals = [(i+da, i+width+db) for da,db in variants]
                scores = [junction(seq, x, y) for x,y in intervals]
                return (max(a+b for a,b,_,_ in scores), max(r[2] for r in scores),
                        max(r[3] for r in scores), duplication(seq,i,i+width), tandem(seq[i:i+width]))
            observed = measure(RADIUS)
            controls = [measure(i) for i in matched_local(seq, width, key)]
            for k, label in enumerate(('microhomology','tir','tir_with_repeat',
                                       'flank_copy','tandem')):
                scores = sorted(s[k] for s in controls)
                summary.append([key,label,observed[k],scores[49],scores[94],scores[-1],
                                sum(s >= observed[k] for s in scores),len(scores)])
    write(dest/'boundaries.tsv', 'source pair comparator delta_start delta_end shift_left '
          'shift_right max_tir tir_with_repeat', boundaries)
    write(dest/'structure.tsv', 'source measure bp median_null p95_null max_null ge_null n_null', summary)


def masking(projections, hits, dest):
    """Use provisional locations only for exclusion. They never define presence."""
    masks, rows = defaultdict(list), []
    for _, genome, chrom, a, b, _ in REGIONS:
        if genome.startswith('GC'):
            masks[genome,'P03'].append((chrom,a,b))
            rows.append([genome,'P03','provisional',chrom,a,b,'.','.'])
    by_accession = {g.split('.')[0]:g for g,_ in masks}
    with projections.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            lid = r['locus_id']
            if lid not in LOCI or lid == 'P03':
                continue
            if r['status'] != 'PASS':
                raise ValueError(r)
            genome = by_accession[r['sample'].split('.')[1]]
            region = r['contig'], int(r['start']), int(r['end'])
            rows.append([genome,lid,'projection',*region,'.','.'])
            masks[genome,lid].append(region)
    for genome in RELATIVES:
        best = {}
        with gzip.open(hits/(genome+'.tsv.gz'), 'rt') as f:
            for row in csv.reader(f, delimiter='\t'):
                lid, side, mode = row[0].split('.')
                if lid not in LOCI or mode != 'full':
                    continue
                n, start, end = map(int, row[2:5])
                if start > WIDTH-49 or end < n-WIDTH+50 or float(row[8]) > 1e-8:
                    continue
                # Including the flanks in the exclusion prevents boundary mismatch
                # (e.g. partial P09 in orena) from generating spurious extra loci.
                key = lid, side
                if key not in best or float(row[7]) > float(best[key][7]):
                    best[key] = row
        for (lid,side), row in sorted(best.items()):
            chrom, n, start = row[1], int(row[2]), int(row[3])-1
            lo, hi = sorted(map(int, row[5:7]))
            masks[genome,lid].append((chrom,lo-1,hi))
            paired = matches = 0
            for x, y in zip(row[9],row[10]):
                if WIDTH <= start < n-WIDTH and x != '-' and y != '-':
                    paired += 1
                    matches += x.upper() == y.upper()
                start += x != '-'
            rows.append([genome,lid,'full_hsp_'+side,chrom,lo-1,hi,paired,matches])
    write(dest/'masks.tsv', 'target locus method contig start end body_paired body_matches', rows)
    return masks


def summarize(hits, width, depth=None):
    """Cluster HSPs within 1 kb. Do not sum paralog counts over assemblies."""
    if depth is None:
        depth = Counter()
    previous, edge = None, -1
    sites = wide = best_score = longest = 0
    for chrom,a,b,x,y,score,ev in sorted(hits):
        if chrom != previous or a > edge+1000:
            previous, edge = chrom, b
            sites += 1
            marked = False
            covered = set()
        edge = max(edge,b)
        best_score, longest = max(best_score,score), max(longest,y-x)
        if not marked and 2*(y-x) >= width and ev <= 1e-4:
            wide += 1
            marked = True
        depth.update(set(range(x,y))-covered)
        covered.update(range(x,y))
    return (best_score,longest,sites,max(depth.values(), default=0),wide)


def report(args, raw, dest):
    masks = masking(args.projections, args.hits, dest)
    with (raw/'queries.tsv').open() as f:
        lengths = {r['source']:int(r['length']) for r in csv.DictReader(f, delimiter='\t')}
    metrics = 'best_bits longest_span regions peak_depth wide_regions'
    profile = defaultdict(list)
    samples, originals, summary, nulls, peaks = [], [], [], [], []
    for genome,_ in assemblies(args.genomes, args.relatives):
        by_source = defaultdict(list)
        for lid in LOCI:
            if not masks[genome,lid]:
                raise ValueError('missing exclusion for '+genome+' '+lid)
        with (raw/(genome+'.tsv')).open() as f:
            for r in csv.reader(f, delimiter='\t'):
                lid,side,i = r[0].split('_')
                key = lid+'_'+side
                chrom = r[1]
                x, y, u, v = map(int, r[2:6])
                a, b = min(u,v)-1, max(u,v)
                host = masks[genome,lid]
                masked = any(c==chrom and a < hi+RADIUS and lo-RADIUS < b for c,lo,hi in host)
                if i=='0':
                    originals.append([genome,int(masked),*r])
                if not masked:
                    by_source[key,int(i)].append((chrom,a,b,x-1,y,float(r[8]),float(r[9])))
        for key,width in lengths.items():
            for i in range(args.reps+1):
                depth = Counter() if i == 0 else None
                scores = summarize(by_source[key,i],width,depth)
                profile[key,i].append(scores)
                if not i:
                    samples.append([genome,key,*scores])
                    if depth:
                        peak = min(k for k,v in depth.items() if v==scores[3])
                        lo, hi = peak, peak+1
                        while lo>0 and depth[lo-1]*2 >= scores[3]:
                            lo -= 1
                        while hi<width and depth[hi]*2 >= scores[3]:
                            hi += 1
                        peaks.append([genome,key,width,peak+1,scores[3],lo+1,hi])
    for key in lengths:
        pooled = []
        for i in range(args.reps+1):
            row = [max(values) for values in zip(*profile[key,i])]
            pooled.append(row)
            nulls.append([key,i,*row])
        for metric, values in zip(metrics.split(),zip(*pooled)):
            value, controls = values[0], sorted(values[1:])
            ge = sum(v >= value for v in controls)
            summary.append([key,metric,value,controls[len(controls)//2],controls[-1],ge,args.reps])
    write(dest/'peaks.tsv','target source width first_peak depth half_start half_end',peaks)
    write(dest/'observed.tsv', 'target excluded '+FIELDS, originals)
    write(dest/'assemblies.tsv', 'target source '+metrics, samples)
    write(dest/'replicates.tsv', 'source shuffle '+metrics, nulls)
    write(dest/'comparison.tsv', 'source measure maximum median_null max_null ge_null n_null', summary)
    shutil.copyfile(raw/'queries.tsv',dest/'queries.tsv')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('fly','genomes','relatives','projections','hits','pairs','output'):
        p.add_argument('--'+key, type=Path, required=True)
    p.add_argument('--reps', type=int, default=39)
    args = p.parse_args()
    if args.reps < 1:
        p.error('at least one shuffle is required')
    args.output.mkdir()
    raw, dest = args.output/'raw', args.output/'tables'
    raw.mkdir()
    dest.mkdir()
    windows = search(args, raw)
    structure(args.pairs, windows, dest)
    report(args, raw, dest)

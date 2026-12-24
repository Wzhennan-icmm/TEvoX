"""Reciprocal transfer of GCA candidate spans to conspecific GCF assemblies."""
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from focus import ASSEMBLIES, FLANK, FLY, loc, read, write

COORD = 'locus_id sample contig start end strand tier'.split()
HIT = 'contig start end strand mapq body_matches body_paired'.split()
INTERVAL = 'sample contig feature start end strand gene transcript'.split()
FOCUS = {'G003165', 'G006058', 'A096928'}


def collect(genome, focus, d):
    records = [r for panel in (genome, genome/'rescue', genome/'one') for r in read(panel/'coords.tsv')]
    for r in read(focus/'transfer.tsv'):
        if r['assembly'].endswith('GCA') and r['reciprocal'] == 'RETURN':
            records.append(dict(r, sample=r['source'], tier='MARINA'))
    if (len(records) != 3844 or len({(r['sample'], r['locus_id']) for r in records}) != len(records)
            or any(r['sample'] not in FLY or int(r['end']) <= int(r['start']) for r in records)):
        raise ValueError('expected 1921 pairs plus MARINA')
    write(d/'source.tsv', COORD, ([r[k] for k in COORD] for r in records))
    crosswalk = [(r['locus_id'], r['reciprocal_both']) for r in read(genome/'overlap/overlaps.tsv')]
    write(d/'previous.tsv', ['locus_id', 'reciprocal_both'], sorted(crosswalk))


def extract(source, records):
    pending = defaultdict(list)
    for k, r in records.items():
        pending[r['contig']].append((k, r))
    queries = bytearray()
    audits = []
    for chrom, seq in loc.fasta_records(source):
        for k, r in pending.pop(chrom, []):
            a, b = int(r['start']) - FLANK, int(r['end']) + FLANK
            status = 'OK'
            if a < 0 or b > len(seq):
                status = 'TRUNCATED'
            elif set(seq[a:b]) - set(b'ACGT'):
                status = 'MASKED'
            else:
                queries += b'>' + k.encode() + b'\n' + seq[a:b] + b'\n'
            audits.append((k, status))
        if not pending:
            break
    if pending:
        raise ValueError('contig not found')
    return bytes(queries), sorted(audits)


def align(d, name, source, target, records):
    data, audits = extract(source, records)
    write(d/(name+'.tsv'), ['locus_id', 'extraction'], audits)
    cmd = ['minimap2', '-cx', 'asm10', '-t1', '--eqx', '-p0.4', '-N20', str(target), '-']
    hits = subprocess.run(cmd, input=data, stdout=subprocess.PIPE, check=True).stdout
    # --eqx produces CIGAR counts only. Never store the query FASTA.
    with gzip.open(d/(name+'.paf.gz'), 'wb') as out:
        out.write(hits)


def transfer(d, name, records):
    valid = {r['locus_id']: r['extraction'] for r in read(d/(name+'.tsv'))}
    if valid.keys() != records.keys():
        raise ValueError('inconsistent extracted queries')
    candidates = defaultdict(list)
    with gzip.open(d/(name+'.paf.gz'), 'rt') as f:
        for row in csv.reader(f, delimiter='\t'):
            k = row[0]
            if valid[k] != 'OK':
                raise ValueError('unexpected masked query')
            n = int(records[k]['end']) - int(records[k]['start'])
            hit = loc.trace(row, n, n, FLANK)
            if hit:
                candidates[k].append(hit)
    accepted = {}
    status = {}
    for k, reason in valid.items():
        if reason != 'OK':
            status[k] = reason
        elif not candidates[k]:
            status[k] = 'NO_SPAN'
        elif len(candidates[k]) != 1:
            status[k] = 'MULTIPLE'
        else:
            h, = candidates[k]
            if not (h['primary'] and 40 <= h['mapq'] < 255):
                status[k] = 'LOW_MAPQ'
            elif h['state'] != 'F':
                status[k] = 'JOIN' if h['state'] == 'J' else 'UNCERTAIN'
            else:
                status[k] = 'LONG'
                accepted[k] = h
    return accepted, status


def original(d, sample):
    return {r['locus_id']: r for r in read(d/'source.tsv') if r['sample'] == sample}


def live(genome, focus, refs, d):
    d.mkdir(parents=True)
    collect(genome, focus, d)
    checks = []
    for sample in FLY:
        sources = [next(refs.glob(ASSEMBLIES[sample[:3]+kind]+'*.fna.gz')) for kind in ('GCA', 'GCF')]
        src, dst = sources
        for path in sources:
            checks.append((path.name, sha256(path.read_bytes()).hexdigest()))
        records = original(d, sample)
        align(d, sample, src, dst, records)
        projected, status = transfer(d, sample, records)
        print(sample, 'projected', Counter(status.values()), flush=True)
        align(d, sample+'-return', dst, src, projected)
        returned, status = transfer(d, sample+'-return', projected)
        print(sample, 'back', Counter(status.values()), flush=True)
    write(d/'genomes.tsv', ['file', 'sha256'], checks)


def overlap_index(projected):
    by_chrom = defaultdict(list)
    for k, r in projected.items():
        by_chrom[r['contig']].append((r['start'], r['end'], k))
    starts, sizes = {}, {}
    for c, rows in by_chrom.items():
        rows.sort()
        starts[c] = [x for x, y, k in rows]
        sizes[c] = max(y-x for x, y, k in rows)

    def intersect(c, a, b):
        if c in starts:
            lo = bisect_left(starts[c], a-5-sizes[c])
            hi = bisect_left(starts[c], b+5)
            for x, y, k in by_chrom[c][lo:hi]:
                if a < y+5:
                    yield k
    return intersect


def gaps(pieces):
    ordered = sorted(set(pieces))
    return {(a, b) for (_, a), (b, _) in zip(ordered, ordered[1:]) if a < b}


def subset(gff, sample, projected):
    # Derive gaps on each full transcript before limiting coordinates to the panel.
    wanted = {r['contig'] for r in projected.values()}
    intersect = overlap_index(projected)
    exons, cds = defaultdict(list), defaultdict(list)
    with gzip.open(gff, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            c, _, feature, a, b, _, s, _, attributes = line.rstrip().split('\t')
            if c not in wanted or feature not in ('gene', 'pseudogene', 'exon', 'CDS', 'region'):
                continue
            a, b = int(a)-1, int(b)
            tags = dict(x.split('=', 1) for x in attributes.split(';') if '=' in x)
            gene = tags.get('gene', tags.get('Name', '.')) if feature != 'region' else '.'
            for tx in tags.get('Parent', '.').split(','):
                if tx != '.' and feature in ('exon', 'CDS'):
                    pool = cds if feature == 'CDS' else exons
                    pool[c, s, gene, tx].append((a, b))
                if any(intersect(c, a, b)):
                    yield sample, c, feature, a, b, s, gene, tx
    for key, pieces in exons.items():
        c, s, gene, tx = key
        coding = gaps(cds.get(key, []))
        for a, b in gaps(pieces):
            if any(intersect(c, a, b)):
                feature = 'coding_intron' if (a, b) in coding else 'intron'
                yield sample, c, feature, a, b, s, gene, tx


def annotate(refs, d):
    checks = []
    with gzip.open(d/'intervals.tsv.gz', 'wt', newline='') as f:
        t = csv.writer(f, delimiter='\t', lineterminator='\n')
        t.writerow(INTERVAL)
        for sample in FLY:
            projected, _ = transfer(d, sample, original(d, sample))
            gff = next(refs.glob(ASSEMBLIES[sample[:3]+'GCF']+'*_genomic.gff.gz'))
            checks.append((gff.name, sha256(gff.read_bytes()).hexdigest()))
            t.writerows(sorted(set(subset(gff, sample, projected))))
    write(d/'annotations.tsv', ['file', 'sha256'], checks)


CONTEXT = ('context genes exon_bp cds_bp intronic coding_intron splice_5bp coding_5bp '
           'edge_distance tx gene_strand intron_start intron_end').split()


def union_length(segments):
    total = end = 0
    for a, b in sorted(segments):
        total += max(0, b-max(a, end))
        end = max(end, b)
    return total


def context(hit, rows):
    x, y = hit['start'], hit['end']
    segments = defaultdict(list)
    genes, near = set(), []
    for r in rows:
        a, b = int(r['start']), int(r['end'])
        kind = r['feature']
        if a >= y or b <= x:
            continue
        segments[kind].append((max(x, a), min(y, b)))
        if r['gene'] != '.':
            genes.add(r['gene'])
        if kind in ('coding_intron', 'intron') and (a <= x and b >= y or max(abs(x-a), abs(y-b)) <= 5):
            near.append((max(abs(x-a), abs(y-b)), kind != 'coding_intron', r['transcript'], r['strand'], a, b))
    if union_length(segments['region']) != y-x:
        raise ValueError('RefSeq region missing')
    exon, cds = (union_length(segments[feature]) for feature in ('exon', 'CDS'))
    intron = int(any(a == x and b == y for kind in ('coding_intron', 'intron') for a, b in segments[kind]))
    coding = int((x, y) in segments['coding_intron'])
    splice = int(any(z[0] <= 5 for z in near))
    exact_coding = int(any(z[0] <= 5 and not z[1] for z in near))
    if cds:
        kind = 'CDS'
    elif exon:
        kind = 'EXON'
    elif intron:
        kind = 'INTRON'
    elif segments['gene'] or segments['pseudogene']:
        kind = 'GENIC'
    else:
        kind = 'INTERGENIC'
    best = min(near, key=lambda z: (z[0] > 5, z[1] if z[0] <= 5 else False, z)) if near else ['.']*6
    return dict(zip(CONTEXT, [kind, ','.join(sorted(genes)) or '.', exon, cds, intron, coding, splice,
                              exact_coding, best[0], *best[2:]]))


def contexts(d, sample, projected):
    intersect = overlap_index(projected)
    features = defaultdict(list)
    with gzip.open(d/'intervals.tsv.gz', 'rt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['sample'] == sample:
                for k in intersect(r['contig'], int(r['start']), int(r['end'])):
                    features[k].append(r)
    return {k: context(h, features[k]) for k, h in projected.items()}


def verdict(source, fwd, rev, status, back_status):
    if fwd is None:
        return 'FWD_' + status, '.'
    if rev is None:
        return 'BACK_' + back_status, '.'
    if rev['contig'] != source['contig'] or rev['strand'] != fwd['strand']:
        return 'DISPLACED', '.'
    err = max(abs(int(source[key])-rev[key]) for key in ('start', 'end'))
    return ('RETURN' if err <= 5 else 'DISPLACED'), err


def score(d, out):
    result = {}
    calls = []
    for sample in FLY:
        records = original(d, sample)
        projected, status = transfer(d, sample, records)
        returned, back_status = transfer(d, sample+'-return', projected)
        annotations = contexts(d, sample, projected)
        for k, source in sorted(records.items()):
            h = projected.get(k)
            b = returned.get(k)
            call, error = verdict(source, h, b, status[k], back_status.get(k))
            context = annotations.get(k, {})
            result[k, sample] = (source['tier'], call, error, context)
            calls.append([*[source[x] for x in COORD], call, error,
                          *((h or {}).get(x, '.') for x in HIT), *((b or {}).get(x, '.') for x in HIT),
                          *(context.get(x, '.') for x in CONTEXT)])
    header = COORD+['call', 'error']+['gcf_'+x for x in HIT]+['back_'+x for x in HIT]+CONTEXT
    write(out/'transfer.tsv', header, calls)
    write(out/'focus.tsv', header, (row for row in calls if row[0] in FOCUS))
    previous = {r['locus_id']: r['reciprocal_both'] for r in read(d/'previous.tsv')}
    paired, totals, states = [], Counter(), Counter()
    splice = []
    evidence = ['genes', 'tx', 'gene_strand', 'intron_start', 'intron_end', 'edge_distance']
    stats = ('total yakuba erecta both exact both_intronic both_coding_intron both_splice_5bp '
             'both_coding_5bp either_exon either_cds both_intergenic').split()
    loci = sorted({k for k, s in result})
    if len(loci) != 1922 or len(result) != 3844:
        raise ValueError('unexpected number of records')
    for k in loci:
        (tier, c1, err1, y), (tier2, c2, err2, e) = (result[k, s] for s in FLY)
        if tier != tier2:
            raise ValueError('different tiers for ' + k)
        ok = c1 == c2 == 'RETURN'
        categories = [z.get('context', '.') for z in (y, e)]
        metrics = [1, int(c1 == 'RETURN'), int(c2 == 'RETURN'), int(ok), int(ok and err1 == err2 == 0)]
        extra = [int(y[f] and e[f]) for f in ('intronic','coding_intron','splice_5bp','coding_5bp')] if ok else []
        if ok:
            if y['coding_5bp'] and e['coding_5bp']:
                splice.append([k, tier, previous.get(k, 'NA'), max(y['edge_distance'], e['edge_distance']),
                               *(z[f] for z in (y, e) for f in evidence)])
            extra.extend([int(y['exon_bp']+e['exon_bp'] > 0), int(y['cds_bp']+e['cds_bp'] > 0),
                          int(categories == ['INTERGENIC', 'INTERGENIC'])])
        paired.append([k, tier, c1, c2, *categories, *metrics[3:], *(extra if ok else ['.']*7)])
        for group in ([tier] if tier == 'MARINA' else [tier, 'GENOME']):
            for metric, value in zip(stats, metrics+extra):
                totals[group, metric] += value
            if ok:
                states[group, categories[0], categories[1]] += 1
    write(out/'splice.tsv', ['locus_id', 'tier', 'reciprocal_both', 'max_distance']+
          [s+'_'+f for s in FLY for f in evidence], splice)
    write(out/'summary.tsv', 'locus_id tier yakuba_call erecta_call yakuba_context erecta_context'.split()+stats[3:], paired)
    write(out/'counts.tsv', ['tier', *stats], ([t, *(totals[t, f] for f in stats)]
          for t in sorted({g for g, f in totals})))
    write(out/'contexts.tsv', 'tier yakuba erecta count'.split(), ((*k, v) for k, v in sorted(states.items())))


if __name__ == '__main__':
    {'align': live, 'annotate': annotate, 'score': score}[sys.argv[1]](*map(Path, sys.argv[2:]))

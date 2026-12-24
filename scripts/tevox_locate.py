#!/usr/bin/env python3
"""Validate outgroup length states from multiple pre-oriented EQX queries.

Joined (J) and full-length (F) name the two allele geometries. Neither
ancestral direction nor TE identity is inferred by this command.
"""
import argparse
from bisect import bisect_left
from collections import defaultdict
import csv
import gzip
from itertools import accumulate
from pathlib import Path
import re
import subprocess
from statistics import median, median_low
from tempfile import TemporaryDirectory

VERSION = '0.5.0-alpha.18'
OPS = re.compile(r'([1-9][0-9]*)([=XID])')
CALL_COLUMNS = ('locus_id', 'genome_id', 'contig', 'start', 'end', 'strand',
                'state', 'sources', 'strong', 'mask')
HIT_COLUMNS = ('source', 'run', 'native', 'contig', 'strand', 'mapq', 'primary',
               'start', 'end', 'state', 'left', 'right', 'far_left', 'far_right',
               'body_matches', 'body_paired', 'near_gap')


def stream(path):
    return gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()


def templates(paths):
    """Return query name -> (locus, genome, inner length) and expected lengths."""
    lookup, lengths = {}, defaultdict(list)
    for path in paths:
        with stream(path) as f:
            reader = csv.DictReader(f, delimiter='\t')
            fields = reader.fieldnames or []
            if not {'locus_id','genome_id','start','end'} <= set(fields) or len(set(fields)) != len(fields):
                raise ValueError(f'invalid template columns in {path}')
            for row in reader:
                if row.get('mask', '.') != '.':
                    continue
                lid, genome = row['locus_id'], row['genome_id']
                a, b = int(row['start']), int(row['end'])
                name = f'{lid}.{genome}'
                if (not lid or not genome or name in lookup or a < 0 or b < a
                        or re.search(r'[,\s]', name) or 0 < b-a < 10):
                    raise ValueError(f'invalid or duplicate template {name}')
                lookup[name] = lid, genome, b-a
                lengths[lid].append(b-a)
    if not lookup:
        raise ValueError('empty template panel')
    typical = {}
    for lid, sizes in lengths.items():
        if not 0 == min(sizes) < max(sizes):
            raise ValueError(f'need both allele states for {lid}')
        typical[lid] = median(s for s in sizes if s)
    return lookup, typical


def mask_index(path):
    """Prefix maxima allow a long nested BED interval to veto a projection."""
    records = defaultdict(list)
    if path:
        with stream(path) as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                chrom, a, b, *_ = line.rstrip().split('\t')
                if not 0 <= int(a) < int(b):
                    raise ValueError(f'invalid BED interval in {path}')
                records[chrom].append((int(a), int(b)))
    index = {}
    for chrom, spans in records.items():
        starts, ends = zip(*sorted(spans))
        index[chrom] = starts, list(accumulate(ends, max))

    def overlaps(chrom, a, b):
        starts, ends = index.get(chrom, ([], []))
        i = bisect_left(starts, b+20)
        return i > 0 and ends[i-1] > a-20
    return overlaps


def anchor(values):
    """A projected boundary is the median implied by nearby exact bases."""
    if len(values) >= 7:
        center = median_low(values)
        if 4*sum(abs(x-center) <= 2 for x in values) >= 3*len(values):
            return center
    return None


def steps(cigar, q, last, t, end):
    """Yield oriented query intervals and target offsets for one EQX record."""
    offset = 0
    for hit in OPS.finditer(cigar):
        if hit.start() != offset:
            raise ValueError('need an EQX CIGAR, run minimap2 -c --eqx')
        offset = hit.end()
        length, op = int(hit[1]), hit[2]
        nxt = q if op == 'D' else q+length
        yield q, nxt, t, op, length
        q = nxt
        if op != 'I':
            t += length
    if offset != len(cigar) or q != last or t != end:
        raise ValueError('inconsistent EQX CIGAR')


def trace(row, body, typical, flank=1200):
    """Project two query boundaries into plus-strand target coordinates.

    Both query flanks have the same length. On a reverse alignment the
    CIGAR starts at n-qend, and the inner boundaries remain flank,n-flank.
    """
    if len(row) < 12 or row[4] not in {'+', '-'}:
        raise ValueError('invalid PAF record')
    n, q0, q1, size, t, end, mq = map(int, (row[i] for i in (1,2,3,6,7,8,11)))
    if (n != 2*flank+body or not 0 <= q0 < q1 <= n or
            not 0 <= t < end <= size or not 0 <= mq <= 255):
        raise ValueError(f'invalid PAF endpoints or template length for {row[0]}')
    if q0 > flank-120 or q1 < n-flank+120:
        return None
    q, last = (q0,q1) if row[4] == '+' else (n-q1,n-q0)
    cigars = [s[5:] for s in row[12:] if s.startswith('cg:Z:')]
    types = [s[5:] for s in row[12:] if s.startswith('tp:A:')]
    if len(cigars) != 1 or len(types) != 1:
        raise ValueError(f'expected one cg and tp tag for {row[0]}')
    lo, hi = flank, n-flank
    far = (min(160, lo-q)-64, min(160, last-hi)-64)
    spans = [(lo-64,lo), (hi,hi+64), (lo-64-far[0],lo-64), (hi+64,hi+64+far[1])]
    matches = [0]*4
    left, right = [], []
    paired = exact = gap = 0
    for q, nxt, t, op, length in steps(cigars[0], q, last, t, end):
        if q < hi and nxt > lo and op in '=X':
            covered = min(hi,nxt)-max(lo,q)
            paired += covered
            if op == '=':
                exact += covered
        if op == '=':
            for i,(x,y) in enumerate(spans):
                if q < y and nxt > x:
                    matches[i] += min(nxt,y)-max(q,x)
            if q < lo-4 and nxt > lo-20:
                left.extend([t-q+lo]*(min(nxt,lo-4)-max(q,lo-20)))
            if q < hi+20 and nxt > hi+4:
                right.extend([t-q+hi]*(min(nxt,hi+20)-max(q,hi+4)))
        elif op in 'ID' and q <= hi+8 and nxt >= lo-8:
            gap = max(gap, length)
    if (min(matches[:2]) < 39 or any(matches[i+2] < .55*far[i] for i in (0,1))):
        return None
    a, b = anchor(left), anchor(right)
    state = '?'
    if a is not None and b is not None and 0 <= a <= size and 0 <= b <= size:
        if abs(b-a) <= 2 and (body or gap <= 3):
            state = 'J'
            a = b = (a+b)//2
        elif abs(b-a-typical) <= max(2, .2*typical):
            if not body or (paired >= .80*body and exact >= .65*body):
                state = 'F'
    return dict(native='F' if body else 'J', contig=row[5], strand=row[4],
                primary=int(types[0] == 'P'), mapq=mq, start=a, end=b,
                state=state, left=matches[0], right=matches[1], far_left=matches[2],
                far_right=matches[3], body_matches=exact, body_paired=paired, near_gap=gap)


def colocated(hits):
    if len({(h['contig'], h['strand']) for h in hits}) != 1:
        return False
    for key in ('start','end'):
        values = [h[key] for h in hits]
        if None in values or max(values)-min(values) > 8:
            return False
    return True


def decide(hits, masked):
    """A repeated seed run is never an independent biological observation."""
    reliable = [h for h in hits if h['primary'] and 40 <= h['mapq'] < 255]
    if not reliable:
        return 'NO_SPAN', None
    sources = sorted({h['source'] for h in reliable})
    if len(sources) < 2:
        return 'SINGLE_SOURCE', None
    if len({(h['source'],h['run']) for h in reliable}) < len(reliable):
        return 'DUPLICATE_PRIMARY', None
    states = {h['state'] for h in reliable}
    if '?' in states or len(states) != 1:
        return 'UNCERTAIN' if '?' in states else 'CONFLICT', None
    state, = states
    if not colocated(reliable):
        return 'DISPLACED', None
    # Even a secondary or low-MAPQ alternative with two supported flanks
    # can veto a placement, but cannot contribute to its positive support.
    if not colocated(hits):
        return 'COMPETITOR', None
    if any(masked(h['contig'], h['start'], h['end']) for h in reliable):
        return 'MASKED', None
    native = {h['native'] for h in reliable}
    if state not in native:
        return 'NO_NATIVE', None
    # Collapse replicate mappings by source before computing endpoints.
    def endpoint(key):
        return median_low([median_low([h[key] for h in reliable if h['source'] == s])
                           for s in sources])
    return 'CALLED', dict(contig=reliable[0]['contig'], strand=reliable[0]['strand'],
                          start=endpoint('start'), end=endpoint('end'), state=state,
                          sources=','.join(sources), strong=int(all(
                              len({h['source'] for h in reliable if h['native']==v}) >= 2
                              for v in ('F','J'))), mask='.')


def distal(row, flank, call):
    """Check target-space outer flanks on a separate or continuous crossing."""
    n, q0, q1, t, end, mq = map(int, (row[i] for i in (1,2,3,7,8,11)))
    if not 40 <= mq < 255 or 'tp:A:P' not in row:
        return
    q, last = (q0,q1) if row[4] == '+' else (n-q1,n-q0)
    lo, hi = flank, n-flank
    widths = (min(last,lo-500)-q, last-max(q,hi+500))
    if max(widths) < 120:
        return
    cigars = [s[5:] for s in row[12:] if s.startswith('cg:Z:')]
    if len(cigars) != 1:
        raise ValueError('missing or duplicate cg for distal alignment')
    offsets = ([],[])
    left_end, right_start = t, end
    for x, y, v, op, _ in steps(cigars[0], q, last, t, end):
        if op == '=':
            if x < lo-500:
                left_end = v+min(lo-500,y)-x
                offsets[0].extend([v-x+lo]*(min(lo-500,y)-x))
            if y > hi+500:
                right_start = min(right_start,v+max(x,hi+500)-x)
                offsets[1].extend([v-x+hi]*(y-max(x,hi+500)))
    for i, values in enumerate(offsets):
        if widths[i] < 120 or len(values) < max(80,.55*widths[i]):
            continue
        bound = call['end' if i else 'start']
        projection = median_low(values)
        passed = (row[5] == call['contig'] and row[4] == call['strand'] and
                  abs(projection-bound) <= 250 and
                  (right_start >= bound if i else left_end <= bound))
        yield dict(side='R' if i else 'L', contig=row[5], strand=row[4],
                   projected=projection, matches=len(values), width=widths[i],
                   status='MATCH' if passed else 'CONFLICT')


def distal_reason(checks):
    if any(h['status'] != 'MATCH' for h in checks):
        return 'DISTAL_CONFLICT'
    if len({h['side'] for h in checks}) != 2:
        return 'DISTAL_INCOMPLETE'
    if len({h['source'] for h in checks}) < 2:
        return 'DISTAL_SINGLE'
    return 'CALLED'


def validate(paths, lookup, flank, accepted):
    checks = defaultdict(list)
    for i, path in enumerate(paths, 1):
        with stream(path) as f:
            for row in csv.reader(f, delimiter='\t'):
                lid, source, _ = lookup[row[0]]
                if lid not in accepted or source not in accepted[lid]['sources'].split(','):
                    continue
                for h in distal(row, flank, accepted[lid]):
                    checks[lid].append(dict(h, source=source, run=i))
    return checks


def named(value):
    key, sep, path = value.partition('=')
    if not key or not sep or not path or re.search(r'[,\s]', key):
        raise argparse.ArgumentTypeError('expected TARGET=PATH')
    return key, Path(path)


def table(stream, fields):
    writer = csv.DictWriter(stream, delimiter='\t', fieldnames=fields, lineterminator='\n')
    writer.writeheader()
    return writer


def fasta_records(path):
    """Read one contig at a time, rejecting ambiguous FASTA identifiers."""
    name, seq, seen = None, bytearray(), set()
    with (gzip.open(path,'rb') if path.suffix=='.gz' else path.open('rb')) as f:
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    yield name,seq
                name = line.split()[0][1:].decode()
                if not name or name in seen:
                    raise ValueError(f'invalid or duplicate FASTA header in {path}')
                seen.add(name)
                seq = bytearray()
            elif line.strip():
                if name is None:
                    raise ValueError(f'invalid FASTA in {path}')
                seq.extend(line.strip().upper())
        if name is not None:
            yield name,seq


def extract_queries(paths, sources, flank, queries, audit):
    """Retrieve pre-oriented allele windows from the original assemblies."""
    by_genome = defaultdict(lambda:defaultdict(list))
    for path in paths:
        with stream(path) as f:
            rows = csv.DictReader(f,delimiter='\t')
            if not {'contig','strand'} <= set(rows.fieldnames or []):
                raise ValueError('FASTA mode needs template contig and strand')
            for r in rows:
                if r.get('mask','.') != '.':
                    continue
                if r['strand'] not in ('+','-') or not r['contig']:
                    raise ValueError('missing template orientation or contig')
                by_genome[r['genome_id']][r['contig']].append(r)
    if set(by_genome) != sources.keys():
        raise ValueError('provide one --source FASTA per template genome')
    complement = bytes.maketrans(b'ACGTRYMKSWBDHVN', b'TGCAYRKMSWVHDBN')
    with queries.open('wb') as out, audit.open('w') as log:
        print('query','status',sep='\t',file=log)
        for genome, groups in sorted(by_genome.items()):
            for c, seq in fasta_records(sources[genome]):
                for r in groups.pop(c,[]):
                    name = r['locus_id']+'.'+genome
                    a,b = int(r['start']),int(r['end'])
                    if b > len(seq):
                        raise ValueError('template beyond contig '+name)
                    if a < flank or b+flank > len(seq):
                        print(name,'TRUNCATED',sep='\t',file=log)
                        continue
                    dna = seq[a-flank:b+flank]
                    if r['strand'] == '-':
                        dna = dna.translate(complement)[::-1]
                    out.write(b'>'+name.encode()+b'\n'+dna+b'\n')
                    print(name,'EXTRACTED',sep='\t',file=log)
            if groups:
                raise ValueError(f'missing contig {min(groups)} in {genome}')


def map_targets(args, output):
    sources, targets = dict(args.source), dict(args.target)
    paths = {p.resolve() for _,p in args.source+args.target}
    if (len(sources) != len(args.source) or len(targets) != len(args.target)
            or targets.keys() & sources.keys() or len(paths) != len(sources)+len(targets)
            or set(args.sensitive)-targets.keys()):
        raise ValueError('expected distinct FASTA names and paths, sensitivity only for targets')
    runs = []
    with TemporaryDirectory(dir=output) as tmp:
        queries = Path(tmp)/'queries.fa'
        extract_queries(args.templates,sources,args.flank,queries,output/'extraction.tsv')
        for g,path in sorted(targets.items()):
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',g):
                raise ValueError('invalid target name '+g)
            for k,w in ([(15,9),(11,5)] if g in args.sensitive else [(15,9)]):
                paf = output/f'{g}.k{k}.paf'
                with paf.open('w') as out, paf.with_suffix('.log').open('w') as log:
                    if queries.stat().st_size:
                        subprocess.run(['minimap2','-x','asm20',f'-k{k}',f'-w{w}','-m35','-n3',
                                        '-s40','-p0.5','-N5','-c','--eqx','-t',str(args.threads),
                                        path.resolve(),queries],stdout=out,stderr=log,check=True)
                runs.append((g,paf))
    return runs


def write_outputs(args, output):
    lookup, typical = templates(args.templates)
    runs = defaultdict(list)
    seen = set()
    required = 620 if args.require_distal else 160
    if args.flank < required:
        raise ValueError(f'need at least {required} bases per flank')
    for g,path in (args.paf or map_targets(args,output)):
        key = path.resolve()
        if key in seen:
            raise ValueError('a PAF cannot be reused across targets or runs')
        seen.add(key)
        runs[g].append(path)
    masks = dict(args.mask)
    if len(masks) != len(args.mask) or masks.keys()-runs.keys():
        raise ValueError('duplicate mask or unknown target in --mask')
    with (output/'calls.tsv').open('x') as c, (output/'audit.tsv').open('x') as a, \
            (output/'spans.tsv').open('x') as h, (output/'distal.tsv').open('x') as d:
        calls = table(c, CALL_COLUMNS)
        audit = table(a, ('locus_id','genome_id','reason','qualified_spans','reliable_sources','state'))
        spans = table(h, ('locus_id','genome_id')+HIT_COLUMNS)
        outer = table(d, ('locus_id','genome_id','source','run','side','contig','strand',
                          'projected','matches','width','status'))
        for g, paths in sorted(runs.items()):
            masked = mask_index(masks.get(g))
            records = defaultdict(list)
            for i,path in enumerate(paths, 1):
                with stream(path) as f:
                    for row in csv.reader(f, delimiter='\t'):
                        if not row or row[0] not in lookup:
                            raise ValueError(f'unknown query in {path} at {row[:1]}')
                        lid, source, body = lookup[row[0]]
                        if source == g:
                            raise ValueError(f'self projection from {source}')
                        hit = trace(row, body, typical[lid], args.flank)
                        if hit is not None:
                            hit.update(source=source, run=i)
                            records[lid].append(hit)
            initial = {lid: decide(records.get(lid, []), masked) for lid in typical}
            accepted = {lid: call for lid,(_,call) in initial.items() if call}
            checks = validate(paths, lookup, args.flank, accepted) if args.require_distal else {}
            for lid in sorted(typical):
                hits = records.get(lid, [])
                key = dict(locus_id=lid, genome_id=g)
                for hit in hits:
                    spans.writerow(dict(key, **hit))
                reason, call = initial[lid]
                if call and args.require_distal:
                    for check in checks.get(lid, []):
                        outer.writerow(dict(key, **check))
                    reason = distal_reason(checks.get(lid, []))
                    if reason != 'CALLED':
                        call = None
                sources = {h['source'] for h in hits if h['primary'] and 40 <= h['mapq'] < 255}
                audit.writerow(dict(key, reason=reason, qualified_spans=len(hits),
                                    reliable_sources=len(sources), state=call['state'] if call else '?'))
                if call:
                    calls.writerow(dict(key, **call))


def run(args):
    """Publish the four tables together only after all targets succeed."""
    if args.output.exists():
        raise ValueError(f'output already exists: {args.output}')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp)/'tables'
        stage.mkdir()
        write_outputs(args, stage)
        stage.rename(args.output)


def main():
    p = argparse.ArgumentParser(prog='tevox-locate', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    p.add_argument('--templates', type=Path, action='append', required=True,
                   help='TSV with locus_id, genome_id, start, end, optional mask. Repeatable.')
    align = p.add_mutually_exclusive_group(required=True)
    align.add_argument('--target', type=named, action='append', metavar='TARGET=FASTA',
                       help='map to each target with minimap2 k15/w9. Repeatable.')
    p.add_argument('--source', type=named, action='append', default=[], metavar='GENOME=FASTA',
                   help='source FASTA per template genome for --target')
    p.add_argument('--sensitive', action='append', default=[], metavar='TARGET',
                   help='also map this target with k11/w5. Repeatable.')
    p.add_argument('--threads',type=int,default=2,help='minimap2 threads in FASTA mode')
    align.add_argument('--paf', type=named, action='append', metavar='TARGET=FILE',
                   help='EQX PAF for locus_id.genome_id queries with equal flanks. Repeatable.')
    p.add_argument('--mask', type=named, action='append', default=[], metavar='TARGET=BED',
                   help='target intervals to veto within 20 bp of either allele')
    p.add_argument('--flank', type=int, default=1200,
                   help='bases per flank (default 1200, minimum 620 distal or 160 local)')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--require-distal', dest='require_distal', action='store_true',
                      help='require concordant evidence beyond 500 bp on both sides (default)')
    mode.add_argument('--allow-local', dest='require_distal', action='store_false',
                      help='local crossing only, less conservative in duplicated regions')
    p.set_defaults(require_distal=True)
    p.add_argument('--output', type=Path, required=True, help='new output directory')
    args = p.parse_args()
    if args.threads < 1 or (args.paf and (args.source or args.sensitive)):
        p.error('use positive threads and supply --source or --sensitive only with --target')
    try:
        run(args)
    except (OSError, ValueError, TypeError, subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__ == '__main__':
    main()

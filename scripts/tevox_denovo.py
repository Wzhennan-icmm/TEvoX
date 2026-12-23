#!/usr/bin/env python3
"""Discover dispersed repeat families from two source genomes without a TE library.

The repeat screen emits review candidates only. An alignment to the same
family in two genomes is not evidence of a shared insertion at one locus.
"""
import argparse
from bisect import bisect_left
from collections import defaultdict, Counter
import csv
import gzip
import itertools
from pathlib import Path
from tempfile import TemporaryDirectory

from tevox_relic import BLAST, convert, entropy, identifier, read_pairs, write

VERSION = '0.5.0-alpha.14'
POSITIONS = 'locus_id genome_id contig start end strand'.split()
SOURCES = 'locus_id genome_id control masked quality saturated orientation hits_left hits_right'.split()
SITES = ('locus_id genome_id rank contig start end strand orientation bits masked array '
         'quality shared_source shared_prior duplication').split()
COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(seq):
    return seq.translate(COMP)[::-1]


def stream(path):
    return gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()


def read(path, fields):
    with stream(path) as f:
        rows = csv.reader(f, delimiter='\t')
        if next(rows, None) != fields:
            raise ValueError('unexpected header in ' + str(path))
        for i, row in enumerate(rows, 2):
            if len(row) != len(fields) or not all(map(identifier, row)):
                raise ValueError(f'invalid fields at {path}:{i}')
            yield row


def named(items):
    result = {}
    for item in items:
        g, sep, path = item.partition('=')
        if not sep or not identifier(g) or g in result or not path:
            raise ValueError('provide unique genome_id=path inputs')
        result[g] = Path(path)
    if len(result) != 2:
        raise ValueError('two different assembly IDs required')
    return result


def fasta(path):
    seqs = {}
    with stream(path) as f:
        key = None
        for line in f:
            if line.startswith('>'):
                key = line[1:].split()
                if not key or key[0] in seqs:
                    raise ValueError('empty or duplicate contig')
                key = key[0]
                seqs[key] = bytearray()
            elif line.strip():
                if key is None:
                    raise ValueError('not FASTA')
                seqs[key].extend(line.strip().upper().encode('ascii'))
    if not seqs:
        raise ValueError('empty FASTA')
    return seqs


def region(dna, c, x, y, strand='+'):
    if c not in dna or not 0 <= x < y <= len(dna[c]) or strand not in ('+', '-'):
        raise ValueError(f'invalid genomic region {c} {x} {y} {strand}')
    seq = dna[c][x:y].decode()
    return seq if strand == '+' else rc(seq)


def masks(path):
    """Index a headered TSV of all intervals to exclude, irrespective of label."""
    data = defaultdict(list)
    with stream(path) as f:
        table = csv.DictReader(f, delimiter='\t')
        fields = ['genome_id', 'contig', 'start', 'end']
        if not table.fieldnames or not set(fields).issubset(table.fieldnames):
            raise ValueError('expected mask columns ' + ' '.join(fields))
        for r in table:
            g, c, x, y = (r[k] for k in fields)
            if not g or not c or not x or not y or not 0 <= int(x) < int(y):
                raise ValueError('invalid mask')
            data[g,c].append((int(x), int(y)))
    index = {}
    for k, values in data.items():
        values.sort()
        index[k] = [a for a, b in values], list(itertools.accumulate((b for a, b in values), max))
    return index


def overlaps(index, g, c, x, y):
    starts, ends = index.get((g, c), ([], []))
    i = bisect_left(starts, y)
    return i > 0 and ends[i-1] > x


def controls(path, probes):
    blocked = set()
    with stream(path) as f:
        for row in csv.reader(f, delimiter='\t'):
            q, _, n, a, b, _, _, _, e, pid, _ = row
            if (q not in probes or int(n) != len(probes[q]) or
                    not 1 <= min(int(a), int(b)) <= max(int(a), int(b)) <= int(n)
                    or not 0 <= float(pid) <= 100 or not 0 <= float(e) < float('inf')):
                raise ValueError('malformed exclusion match')
            if float(e) <= 1e-8 and float(pid) >= 85 and 10*(abs(int(a)-int(b))+1) >= 7*int(n):
                blocked.add(q)
    return blocked


def hits(path, probes, dna):
    """Keep the first 1,025 per probe to detect overflow, never pass a saturated probe."""
    found = defaultdict(list)
    with stream(path) as f:
        for row in csv.reader(f, delimiter='\t'):
            if len(row) != 13 or row[0] not in probes or int(row[2]) != len(probes[row[0]]):
                raise ValueError('unexpected BLASTN query or columns')
            if float(row[7]) < 60 or float(row[8]) > 1e-6 or float(row[9]) < 75:
                continue
            h = convert(row)
            if int(row[3]) > int(row[4]):
                raise ValueError('forward query coordinates required')
            if (not 0 <= h.qs < h.qe <= h.length or
                    row[11].upper().replace('-', '') != probes[h.query][h.qs:h.qe] or
                    row[12].upper().replace('-', '') != region(dna,h.ref,h.rs,h.re,h.strand)):
                raise ValueError('BLASTN sequence inconsistent with assembly for ' + h.query)
            if (min(h.qe-h.qs,h.re-h.rs) < 45 or (h.qe-h.qs)*5 < h.length*3
                    or h.entropy < 4 or len(found[h.query]) > 1024):
                continue
            # Column j denotes the left-probe base j, even on the reverse strand.
            aligned = ''.join(s for q,s in zip(row[11],row[12]) if q!='-').upper()
            found[h.query].append((h, 'N'*h.qs+aligned+'N'*(h.length-h.qe)))
    return found


def same(x, y, a, b):
    return 10*(min(y,b)-max(x,a)) >= 7*max(y-x,b-a)


def proximity(c, x, y, d, a, b, radius):
    return c == d and max(a-y, x-b) <= radius


def context(seq, x, y):
    if x < 256 or y+256 > len(seq):
        return None
    flanks = [seq[x-256:x].decode(), seq[y:y+256].decode()]
    if any(set(s)-set('ACGT') or entropy(s) < 4 for s in flanks):
        return None
    return tuple({min(t,rc(t)) for t in (s[i:i+9] for i in range(len(s)-8))}
                 for s in flanks)


def shared(a, b):
    return bool(a and b and any(len(x & y) >= 8 for x in a for y in b))


def duplication(seq, x, y):
    """Report a local direct-repeat length, without inferring its origin."""
    for k in range(12,4,-1):
        if x < k or y+k > len(seq):
            continue
        flank = seq[x-k:x]
        if seq[y:y+k] == flank and len(set(flank)) >= 3 and not set(flank)-set(b'ACGT'):
            return k
    return 0


def combine(left, right):
    if max(len(left),len(right)) > 1024:
        return None
    by_contig = defaultdict(list)
    for h, _ in right:
        by_contig[h.ref].append(h)
    possible = []
    for a, columns in left:
        for b in by_contig[a.ref]:
            if same(a.rs,a.re,b.rs,b.re):
                possible.append((min(a.bits,b.bits),a,b,columns))
                if len(possible)>8192:
                    return None
    pairs = []
    for score,a,b,columns in sorted(possible, reverse=True):
        x, y = min(a.rs,b.rs), max(a.re,b.re)
        if any(a.ref==c and same(x,y,i,j) and (a.strand==b.strand)==(u.strand==v.strand)
               for c,i,j,u,v,_,_ in pairs):
            continue
        pairs.append((a.ref,x,y,a,b,score,columns))
        if len(pairs)>256:
            return None
    return pairs


def measure(locus, g, source, left, right, blocked, mask, dna):
    c0, x0, y0, direction, side = source
    local = context(dna[c0],x0,y0)
    paired = combine(left,right)
    orientations, remote = set(), []
    for c,x,y,a,b,score,columns in paired or []:
        relative = '+' if a.strand == b.strand else '-'
        if proximity(c,x,y,c0,x0,y0,50000):
            if c==c0 and same(x,y,x0,y0) and (a,b)[side].strand==direction:
                orientations.add(relative)
        else:
            remote.append((c,x,y,a,b,score,columns,relative))
    ori = next(iter(orientations)) if len(orientations)==1 else 'UNKNOWN'
    seed = (locus,g,int(blocked),int(overlaps(mask,g,c0,x0,y0)),int(bool(local)),
            int(paired is None),ori,len(left),len(right))
    sites, host, profiles = [], [], {}
    for j,(c,x,y,a,b,score,columns,rel) in enumerate(remote,1):
        flank = context(dna[c],x,y)
        conflict = [str(k) for k,prev in enumerate(host,1) if shared(flank,prev)]
        host.append(flank)
        array = any(proximity(c,x,y,d,i,t,2000) and (y<=i or t<=x)
                    for d,i,t,*_ in remote)
        exact = all((h.qs,h.qe,h.rs,h.re)==(0,h.length,x,y) for h in (a,b))
        dup = duplication(dna[c],x,y) if exact else 0
        sites.append((locus,g,j,c,x,y,a.strand,rel,score,int(overlaps(mask,g,c,x,y)),
                      int(array),int(bool(flank)),int(shared(flank,local)),','.join(conflict) or 'none',dup))
        profiles[locus,g,j] = columns
    return seed,sites,profiles


def collect(args, folder):
    assemblies, targets = named(args.assembly), named(args.hits)
    if targets.keys()!=assemblies.keys():
        raise ValueError('assembly/hit IDs disagree')
    with args.pairs.open() as f:
        pairs = read_pairs(f)
    mask, sources, probes = masks(args.mask), {}, {}
    dna = {g:fasta(p) for g,p in assemblies.items()}
    for k,g,c,a,b,strand in read(args.positions,POSITIONS):
        if k not in pairs or g not in dna or (k,g) in sources:
            raise ValueError('unexpected source position or duplicate')
        side = list(dna).index(g)
        probes[pairs[k][side]] = region(dna[g],c,int(a),int(b),strand)
        sources[k,g] = c,int(a),int(b),strand,side
    if len(sources)!=2*len(pairs):
        raise ValueError('each locus requires one source per assembly')
    blocked = controls(args.controls,probes)
    seeds, sites, profiles = [], [], {}
    for g,path in targets.items():
        found = hits(path,probes,dna[g])
        for k,(u,v) in pairs.items():
            seed, rows, cols = measure(k,g,sources[k,g],found[u],found[v],
                                       u in blocked or v in blocked,mask,dna[g])
            seeds.append(seed)
            sites.extend(rows)
            profiles.update(cols)
    write(folder/'sources.tsv',SOURCES,seeds)
    write(folder/'sites.tsv',SITES,sites)
    return profiles


def partition(groups):
    """Coalesce nominations reusing a dispersed interval in either species."""
    parent = {k:k for k in groups}

    def root(k):
        while k!=parent[k]:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k

    index = defaultdict(list)
    for k, genomic in groups.items():
        for g,c,x,y in genomic:
            index[g,c].append((x,y,k))
    for entries in index.values():
        active = []
        for x,y,k in sorted(entries):
            active = [r for r in active if r[1]>x]
            for a,b,locus in active:
                if same(x,y,a,b):
                    i,j = sorted([root(k),root(locus)])
                    parent[j] = i
            active.append((x,y,k))
    return {k:root(k) for k in groups}


def consensus(rows):
    """Keep only concordant ≥60% positions with two calls per genome."""
    def vote(bases):
        counts = Counter(b for b in bases if b in 'ACGT')
        total = sum(counts.values())
        if total>=2:
            b, n = counts.most_common(1)[0]
            if n*5>=3*total:
                return b
        return 'N'
    profiles = [[vote(col) for col in zip(*seqs)] for seqs in rows]
    return ''.join(a if a==b else 'N' for a,b in zip(*profiles))


def decide(folder, profiles=None):
    """Recompute all decisions given source checks and unselected paired-site metrics."""
    sources, per, genomes = {}, defaultdict(list), []
    for k,g,v,m,q,s,o,n,t in read(folder/'sources.tsv',SOURCES):
        if ((k,g) in sources or o not in ('+', '-', 'UNKNOWN') or
                set([v,m,q,s])-{'0','1'} or not 0<=int(n)<=1025 or not 0<=int(t)<=1025):
            raise ValueError('invalid or duplicate source checks')
        if g not in genomes:
            genomes.append(g)
        sources[k,g] = int(v) or int(m), int(q), int(s), o
    loci = sorted({k for k,g in sources})
    if not loci or len(genomes)!=2 or len(sources)!=2*len(loci):
        raise ValueError('missing or duplicate assembly')
    for r in read(folder/'sites.tsv',SITES):
        k,g,j,c,x,y,strand,o,score,m,a,q,s,shared_ids,dup = r
        j,x,y,dup = int(j),int(x),int(y),int(dup)
        links = set() if shared_ids=='none' else set(map(int,shared_ids.split(',')))
        if ((k,g) not in sources or j!=len(per[k,g])+1 or j>256 or not 0<=x<y or
                strand not in ('+', '-') or o not in ('+', '-') or not 60<=float(score)<float('inf')
                or set([m,a,q,s])-{'0','1'} or (dup!=0 and not 5<=dup<=12)
                or any(i<1 or i>=j for i in links)):
            raise ValueError('invalid site evidence')
        per[k,g].append((j,c,x,y,o,m,a,q,s,links,dup))

    audit, results, clusters, copies = [], [], {}, {}
    for k in loci:
        seed = [sources[k,g] for g in genomes]
        if any(v for v,q,s,o in seed):
            status = 'EXCLUDED'
        elif any(s for v,q,s,o in seed):
            status = 'SATURATED'
        elif not all(q for v,q,s,o in seed):
            status = 'SOURCE_FLANK'
        elif seed[0][3]!=seed[1][3] or seed[0][3]=='UNKNOWN':
            status = 'SOURCE_PAIR'
        else:
            status = 'ELIGIBLE'
        genomic, counts, dups = [], [], []
        for g in genomes:
            chosen, records, repeats = set(), [], Counter()
            for j,c,x,y,o,m,a,q,s,links,dup in per[k,g]:
                if status!='ELIGIBLE':
                    reason = status
                elif o!=seed[0][3]:
                    reason = 'ORIENTATION'
                elif m=='1':
                    reason = 'MASK'
                elif a=='1':
                    reason = 'ARRAY'
                elif q=='0':
                    reason = 'FLANK'
                elif s=='1' or links & chosen:
                    reason = 'SHARED_HOST'
                elif any(proximity(c,x,y,*prior,50000) for prior in records):
                    reason = 'LOCAL'
                else:
                    reason = 'DISPERSED'
                    chosen.add(j)
                    records.append((c,x,y))
                    genomic.append((g,c,x,y))
                    if dup:
                        repeats[dup]+=1
                audit.append((k,g,j,c,x,y,reason))
            copies[k,g] = sorted(chosen)
            counts.extend([len(per[k,g]),len(chosen)])
            dups.append({n for n,freq in repeats.items() if freq>=2})
        if status=='ELIGIBLE':
            if min(counts[1::2])>=2:
                status = 'REPEAT_REVIEW'
                clusters[k] = genomic
            else:
                status = 'FEW_COPIES'
        lengths = ','.join(map(str,sorted(dups[0] & dups[1]))) or '.'
        results.append([k,status,genomes[0],*counts[:2],genomes[1],*counts[2:],lengths])
    family = partition(clusters)
    write(folder/'decisions.tsv', 'locus_id genome_id rank contig start end decision'.split(),audit)
    write(folder/'families.tsv', 'locus_id status genome1 paired1 dispersed1 genome2 paired2 dispersed2 shared_dup_lengths group'.split(),
          (r+[family.get(r[0],'.')] for r in results))
    if profiles is not None:
        with (folder/'consensus.fa').open('w') as out:
            for k in sorted(set(family.values())):
                seq = consensus([[profiles[k,g,j] for j in copies[k,g]] for g in genomes])
                print('>'+k,seq,sep='\n',file=out)
    return len(set(family.values()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    parser.add_argument('--assembly',action='append',help='genome_id=FASTA, left then right')
    parser.add_argument('--hits',action='append',help='genome_id=BLASTN table, outfmt "' + BLAST + '"')
    parser.add_argument('--controls',type=Path,help='hits to excluded regions without the last two columns')
    parser.add_argument('--mask',type=Path,help='TSV of all source and copy regions to reject')
    parser.add_argument('--pairs',type=Path,help='locus_id, left_id, right_id TSV')
    parser.add_argument('--positions',type=Path,help='source probes, zero-based half-open intervals')
    parser.add_argument('--consensus',action='store_true',help='emit partial consensuses on fresh runs only')
    parser.add_argument('--replay',type=Path,help='saved sources.tsv and sites.tsv directory')
    parser.add_argument('--output',type=Path,required=True,help='new output directory')
    args=parser.parse_args()
    raw=[args.assembly,args.hits,args.controls,args.mask,args.pairs,args.positions]
    if (args.replay and (any(raw) or args.consensus)) or (not args.replay and not all(raw)):
        parser.error('provide all six raw inputs or --replay alone')
    try:
        if args.output.exists():
            raise ValueError('use a new output directory')
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            folder=Path(tmp)/'run'
            folder.mkdir()
            profiles=None
            if args.replay:
                for name in ('sources.tsv','sites.tsv'):
                    (folder/name).write_bytes((args.replay/name).read_bytes())
            else:
                profiles=collect(args,folder)
            count=decide(folder,profiles if args.consensus else None)
            folder.rename(args.output)
            print(count,'repeat groups for review. No insertion states inferred.')
    except (OSError, ValueError, csv.Error, OverflowError) as exc:
        parser.error(str(exc))


if __name__=='__main__':
    main()

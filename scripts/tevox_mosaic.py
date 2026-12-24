#!/usr/bin/env python3
"""Reconstruct orthologous long alleles. Emit possible TE homologies for review only.

Input is a TSV headed locus_id sample group left body right. Orient every
allele consistently at each locus and use the same group for related samples.
A reconstructed allele does not determine insertion polarity or TE identity.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import NamedTuple

from tevox_relic import BLAST, VETO, convert, identifier, write

VERSION = '0.5.0-alpha.15'
ALLELES = 'locus_id sample group left body right'.split()
QUERIES = 'query locus_id kind sample group length sha256 projection support'.split()
HITS = 'query ref excluded strand qs qe rs re bits evalue identity entropy register'.split()
SUMMARY = ('locus_id status samples groups size secure singleton masked '
           'top_ref bits evalue native_groups strong_native_groups competing '
           'crossing_sources excluded_refs').split()
LIMIT = 2048


class Hit(NamedTuple):
    ref: str
    excluded: bool
    strand: str
    qs: int
    qe: int
    rs: int
    re: int
    bits: float
    evalue: float
    identity: float
    entropy: float
    register: dict


def rows(path, fields):
    with path.open() as f:
        reader = csv.reader(f, delimiter='\t')
        if next(reader, None) != fields:
            raise ValueError('expected header ' + ' '.join(fields))
        for r in reader:
            if len(r) != len(fields) or not all(identifier(x) for x in r):
                raise ValueError('bad row in ' + str(path))
            yield r


def alleles(path):
    loci = defaultdict(dict)
    assignments = {}
    for k,s,g,l,b,r in rows(path, ALLELES):
        if s in loci[k] or assignments.setdefault(s,g) != g:
            raise ValueError('duplicate or inconsistent sample ' + s)
        l,b,r = l.upper(), b.upper(), r.upper()
        if (not 1 <= len(b) <= LIMIT or len(l) != 120 or len(r) != 120
                or set(l+b+r)-set('ACGT')):
            raise ValueError('require ACGT, 120 bp flanks, and 1..2048 bp body at ' + k)
        loci[k][s] = (g,l,b,r)
    if not loci:
        raise ValueError('no alleles')
    return loci


def align(pivot, query):
    """Global affine gaps, score +2/-2 and gap penalty 5 + (length - 1).

    Return query indices at pivot positions and at insertions before the
    next pivot position. Trace flags are separate for each gap direction.
    """
    n,m = len(pivot),len(query)
    if pivot == query:
        return list(range(n)), {}
    prev = [0] + [-4-j for j in range(1,m+1)]
    vertical = [-10**8]*(m+1)
    trace = []
    for i,x in enumerate(pivot,1):
        cost = [-4-i]+[0]*m
        marks = bytearray(m+1)
        horizontal = -10**8
        for j,y in enumerate(query,1):
            flags = 0
            if vertical[j]-1 >= prev[j]-5:
                vertical[j] -= 1
                flags = 4
            else:
                vertical[j] = prev[j]-5
            if horizontal-1 >= cost[j-1]-5:
                horizontal -= 1
                flags |= 8
            else:
                horizontal = cost[j-1]-5
            diag = prev[j-1] + (2 if x==y else -2)
            if diag >= vertical[j] and diag >= horizontal:
                cost[j] = diag
            elif vertical[j] >= horizontal:
                cost[j] = vertical[j]
                flags |= 1
            else:
                cost[j] = horizontal
                flags |= 2
            marks[j] = flags
        prev = cost
        trace.append(marks)
    i,j,state = n,m,0
    cells = [None]*n
    extra = defaultdict(list)
    while i or j:
        f = trace[i-1][j] if i and j else 1 if i else 2
        if state==0:
            state = f & 3
        if state==1:
            i -= 1
            state = 1 if f & 4 else 0
        elif state==2:
            j -= 1
            extra[i].append(j)
            state = 2 if f & 8 else 0
        else:
            i -= 1
            j -= 1
            cells[i] = j
    return cells,{i:indices[::-1] for i,indices in extra.items()}


def ballot(votes):
    if not votes:
        return 'N',0
    base,n = Counter(votes).most_common(1)[0]
    return (base,n) if 5*n >= 3*len(votes) else ('N',0)


def reconstruct(data):
    """Reference-independent alignment with one vote per sampling group."""
    pivot = min(data,key=lambda s:(-len(data[s][2]),s))
    template = data[pivot][2]
    pairs = {}
    mapping = {}
    for s,(_,_,b,_) in data.items():
        cells,extra = align(template,b)
        mapping[s] = [-1]*len(b)
        # Incompatible leaves stay in the native and context audits but
        # cannot vote or corroborate the reconstructed TE coordinates.
        matches = sum(j is not None and b[j]==template[i] for i,j in enumerate(cells))
        if 2*matches >= len(b):
            pairs[s] = cells,extra
    result, support = [], []

    def append(col):
        votes = defaultdict(list)
        for s,j in col.items():
            if j is not None:
                mapping[s][j] = len(result)
                votes[data[s][0]].append(data[s][2][j])
        by_group = [ballot(v)[0] for v in votes.values()]
        base,count = ballot([b for b in by_group if b!='N'])
        if count==1 and len(by_group)>1:
            base,count = 'N',0
        result.append(base)
        support.append(str(min(count,2)))

    for i in range(len(template)+1):
        widths = {len(extra[i]) for _,extra in pairs.values() if i in extra}
        if len(widths)==1:
            # Do not left-justify insertions of different lengths.
            for j in range(next(iter(widths))):
                append({s:extra[i][j] for s,(_,extra) in pairs.items() if i in extra})
        if i < len(template):
            append({s:cells[i] for s,(cells,_) in pairs.items()})
    return ''.join(result), ''.join(support), mapping


def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def queries(data, out, temp):
    table = []
    with (temp/'bodies.fa').open('w') as bodies, (temp/'host.fa').open('w') as host, \
            (out/'consensus.fa').open('w') as fasta:
        def emit(kind,s,g,seq,projection='-',support='-'):
            key = 'Q%07d' % (len(table)+1)
            print('>'+key,seq,sep='\n',file=host if kind=='host' else bodies)
            table.append([key,k,kind,s,g,len(seq),digest(seq),projection,support])
        for k,group in sorted(data.items()):
            seq,support,mapping = reconstruct(group)
            print('>'+k,seq,sep='\n',file=fasta)
            emit('joint','-','-',seq,support=support)
            for s,(g,l,b,r) in sorted(group.items()):
                emit('native',s,g,b,','.join(map(str,mapping[s])))
                emit('host',s,g,l+b+r)
    write(out/'queries.tsv',QUERIES,table)


def library_refs(path):
    refs = set()
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                fields = line[1:].split()
                if not fields or not identifier(fields[0]) or fields[0] in refs:
                    raise ValueError('duplicate or missing FASTA name')
                refs.add(fields[0])
    if not refs:
        raise ValueError('empty FASTA')
    return refs


def registers(row):
    """Map aligned query offsets to forward reference positions, including mismatches."""
    i,j = int(row[3])-1,int(row[5])-1
    dx = 1 if int(row[4])>i else -1
    dy = 1 if int(row[6])>j else -1
    for x,y in zip(row[11],row[12]):
        if x!='-' and y!='-':
            yield str(i)+':'+str(j)
        if x!='-':
            i += dx
        if y!='-':
            j += dy


def complexity(seq):
    """Trinucleotide entropy on contiguous, called columns of an HSP."""
    s = seq.upper().replace('-', '')
    words = Counter(s[i:i+3] for i in range(len(s)-2)
                    if not set(s[i:i+3])-set('ACGT'))
    n = sum(words.values())
    return round(-sum(c/n*math.log2(c/n) for c in words.values()),6)


def search(args, out, temp):
    refs = library_refs(args.library)
    excluded = set(args.exclude_refs.read_text().splitlines())
    if not excluded <= refs:
        raise ValueError('excluded references absent from supplied library')
    excluded.update(r for r in refs if VETO.search(r))
    controls = library_refs(args.controls)
    if controls & refs:
        raise ValueError('use distinct identifiers for library and exclusion controls')
    tables = []
    for kind,subject,blocked,expect in [('bodies',args.library,False,'.05'),
                                         ('host',args.library,False,'1e-7'),
                                         ('bodies',args.controls,True,'1e-5')]:
        dest = temp/'alignments.tsv'
        cmd = [args.blastn,'-task','blastn','-query',str(temp/(kind+'.fa')),
               '-subject',str(subject),'-word_size','7','-dust','no',
               '-reward','1','-penalty','-1','-gapopen','3','-gapextend','2',
               '-max_target_seqs',str(max(5,len(controls if blocked else refs))),
               '-evalue',expect,'-outfmt',BLAST,'-out',str(dest)]
        subprocess.run(cmd,check=True)
        with dest.open() as f:
            for row in csv.reader(f,delimiter='\t'):
                # BLAST may retain IUPAC symbols from the reference FASTA.
                row[12] = ''.join(c if c in 'ACGT-' else 'N' for c in row[12].upper())
                h = convert(row)
                if h.ref not in (controls if blocked else refs):
                    raise ValueError('unknown reference identifier '+h.ref)
                tables.append((h.query,h.ref,int(blocked or h.ref in excluded),h.strand,
                               h.qs,h.qe,h.rs,h.re,h.bits,row[8],row[9],
                               min(complexity(row[11]),complexity(row[12])),
                               ','.join(registers(row))))
    write(out/'hits.tsv',HITS,sorted(tables))


def restore(out):
    qmap, groups, loc = {}, {}, defaultdict(dict)
    for q,k,t,s,g,n,sha,projection,support in rows(out/'queries.tsv',QUERIES):
        n = int(n)
        if (q in qmap or (t,s) in loc[k] or n<1 or len(sha)!=64
                or any(c not in '0123456789abcdef' for c in sha)):
            raise ValueError('duplicate or invalid query '+q)
        indices = ()
        if t=='joint':
            if (s,g,projection)!=('-','-','-') or len(support)!=n or set(support)-set('012'):
                raise ValueError('invalid support map')
        else:
            if groups.setdefault(s,g)!=g or support!='-':
                raise ValueError('inconsistent origin')
            if t=='native':
                indices = tuple(map(int,projection.split(',')))
                idx = [v for v in indices if v!=-1]
                if (len(indices)!=n or n>LIMIT or any(v<0 for v in idx)
                        or any(a>=b for a,b in zip(idx,idx[1:]))):
                    raise ValueError('invalid coordinate projection')
            elif t!='host' or projection!='-':
                raise ValueError('invalid query type')
        loc[k][t,s] = q
        qmap[q] = (n,g,indices,support)
    if not loc:
        raise ValueError('empty query table')
    for k,ids in loc.items():
        native = {s for t,s in ids if t=='native'}
        if (('joint','-') not in ids or not native
                or native!={s for t,s in ids if t=='host'}):
            raise ValueError('missing consensus, native or flanks at '+k)
        n,_,_,support = qmap[ids['joint','-']]
        possible = [set() for _ in range(n)]
        for s in native:
            size,g,mapping,_ = qmap[ids['native',s]]
            if size+240!=qmap[ids['host',s]][0] or max(mapping)>=n:
                raise ValueError('invalid consensus or host coordinates')
            for i in mapping:
                if i>=0:
                    possible[i].add(g)
        if any(int(level)>len(possible[i]) for i,level in enumerate(support)):
            raise ValueError('insufficient groups')
    hits = defaultdict(list)
    for q,ref,excluded,z,qs,qe,rs,re,bits,e,ident,ent,pairs in rows(out/'hits.tsv',HITS):
        reg = {}
        for item in pairs.split(','):
            i,j = map(int,item.split(':'))
            if i in reg:
                raise ValueError('repeated query offset')
            reg[i] = j
        h = Hit(ref,excluded=='1',z,int(qs),int(qe),int(rs),int(re),float(bits),
                float(e),float(ident),float(ent),reg)
        targets = [reg[i] for i in sorted(reg)]
        if (q not in qmap or excluded not in ('0','1') or z not in ('+','-')
                or not 0<=h.qs<h.qe<=qmap[q][0] or not 0<=h.rs<h.re
                or not 0<=h.identity<=100 or not 0<=h.entropy<=6
                or not 0<=h.evalue<=.05 or not 0<h.bits<math.inf
                or not h.qs<=min(reg)<=max(reg)<h.qe or not h.rs<=min(targets)<=max(targets)<h.re
                or any((a>=b if z=='+' else a<=b) for a,b in zip(targets,targets[1:]))):
            raise ValueError('invalid hit '+q)
        hits[q].append(h)
    return loc,qmap,hits


def strong(h,n):
    return (h.evalue<=1e-7 and h.identity>=70 and h.entropy>=3.7
            and h.qe-h.qs>=32 and 5*(h.qe-h.qs)>=2*n)


def agrees(first, second):
    return sum(abs(first[x]-second[x])<=5 for x in first.keys() & second.keys())>=18


def crossing(hit,size):
    core = min(size+120,hit.qe)-max(120,hit.qs)
    return (hit.evalue<=1e-7 and (2*core>=size or core>=40)
            and max(120-hit.qs,hit.qe-size-120)>=25)


def evaluate(k,ids,qmap,hits):
    joint = ids['joint','-']
    n,_,_,support = qmap[joint]
    core, wider, native = set(),set(),defaultdict(list)
    species,groups = set(),set()
    for (kind,s),q in ids.items():
        m,g,mapping,_ = qmap[q]
        if kind=='native':
            species.add(s)
            groups.add(g)
        for h in hits[q]:
            if kind=='host':
                if crossing(h,m-240):
                    wider.add(s)
            elif h.excluded:
                if h.evalue<=1e-5 and h.qe-h.qs>=24:
                    core.add(h.ref)
            elif kind=='native' and h.qe-h.qs>=22 and h.identity>=65 and h.evalue<=.05:
                register = {mapping[i]:j for i,j in h.register.items() if mapping[i]>=0}
                native[h.ref,h.strand].append((g,register,strong(h,m)))

    # Baseline requires two independent groups on the same target segment.
    # Its candidate list is kept even for loci vetoed by full context.
    baseline = {}
    for (ref,z),aligned in native.items():
        for g,register,ok in aligned:
            if not ok:
                continue
            good = {other for other,reg,valid in aligned if valid and agrees(register,reg)}
            if g in good and len(good)>len(baseline.get(ref,())):
                baseline[ref] = sorted(good)
    joint_hits = sorted(hits[joint],key=lambda h:(-h.bits,h.evalue,h.ref,h.rs,h.qs,h.strand))
    top = joint_hits[0] if joint_hits else None
    competing, sources = set(),set()
    if top:
        for h in joint_hits[1:]:
            if h.bits < top.bits-8:
                break
            if (top.ref,top.strand)!=(h.ref,h.strand) or not agrees(top.register,h.register):
                competing.add(h.ref)
        for g,register,_ in native[top.ref,top.strand]:
            if agrees(top.register,register):
                sources.add(g)
    if core:
        status = 'EXCLUDED'
    elif wider:
        status = 'CROSSES_BOUNDARY'
    elif len(groups)<2:
        status = 'ONE_LINEAGE'
    elif n<32:
        status = 'SHORT'
    elif not top:
        status = 'NO_MATCH'
    elif top.excluded or not strong(top,n):
        status = 'WEAK'
    elif sum(support[i]=='2' for i in top.register)<24:
        status = 'UNSUPPORTED_COLUMNS'
    elif competing:
        status = 'COMPETING'
    elif len(sources)<2:
        status = 'NO_CONFIRMATION'
    else:
        status = 'HOMOLOGY_REVIEW'
    row = [k,status,len(species),len(groups),n,support.count('2'),support.count('1'),
           support.count('0'),top.ref if top else '.',top.bits if top else '.',
           top.evalue if top else '.',len(sources),max(map(len,baseline.values()),default=0),
           len(competing),len(wider),len(core)]
    details = []
    for check,names in [('NATIVE_SUPPORT',sources),('COMPETITOR',competing),
                        ('CONTEXT',wider),('VETO',core)]:
        details.extend((k,check,name) for name in sorted(names))
    details.extend((k,'BASELINE',ref) for ref in sorted(baseline) if len(baseline[ref])>=2)
    return row,details


def score(out):
    loci,qmap,hits = restore(out)
    result,details = [],[]
    for k,ids in sorted(loci.items()):
        row,notes = evaluate(k,ids,qmap,hits)
        result.append(row)
        details.extend(notes)
    write(out/'summary.tsv',SUMMARY,result)
    write(out/'audit.tsv',['locus_id','check','value'],details)
    return Counter(r[1] for r in result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--alleles',type=Path,help='oriented TSV with exactly 120 bp each side, ACGT only')
    p.add_argument('--library',type=Path,help='complete reference FASTA, including flagged references')
    p.add_argument('--exclude-refs',type=Path,help='one library ID per line, veto only')
    p.add_argument('--controls',type=Path,help='excluded historical sequences in a separate FASTA')
    p.add_argument('--blastn',default='blastn')
    p.add_argument('--replay',type=Path,help='rerun decisions from saved queries.tsv and hits.tsv')
    p.add_argument('--output',type=Path,required=True,help='new directory')
    a = p.parse_args()
    fresh = a.alleles,a.library,a.exclude_refs,a.controls
    if (a.replay and any(fresh)) or (not a.replay and not all(fresh)):
        p.error('provide --replay alone or all four inputs')
    try:
        if a.output.exists():
            raise ValueError('use a new output directory')
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=a.output.parent) as d:
            temp = Path(d)
            out = temp/'output'
            out.mkdir()
            if a.replay:
                for name in ['queries.tsv','hits.tsv']:
                    (out/name).write_bytes((a.replay/name).read_bytes())
            else:
                queries(alleles(a.alleles),out,temp)
                search(a,out,temp)
            counts = score(out)
            out.rename(a.output)
            print('Homology review only.',dict(counts))
    except (OSError, ValueError, csv.Error, subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()

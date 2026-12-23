"""Score TE-only outgroup crossings before fitting any phylogeny."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import combinations
from pathlib import Path
import re
from statistics import median_low

from te_panel import INGROUP, TARGETS, coordinates, records, retained, read_fasta
from tevox_direct import SPAN, WINDOW, neighborhood
from tevox_orthology import edit_distance
from polarity_score import supports, select, distance


COLUMNS = 'locus_id genome_id contig start end strand state sources strong mask'.split()
HIT = 'contig start end strand mode mapq matched left_paired left_matches right_paired right_matches body_length body_paired body_matches boundary_gaps'.split()
BLOCK = {'BOTH_FORMS','COMPETITOR','DISTAL_CONFLICT'}


def write(path, keys, rows):
    with path.open('x') as f:
        table = csv.DictWriter(f, fieldnames=keys, delimiter='\t', lineterminator='\n', restval='.')
        table.writeheader()
        table.writerows(rows)


def paf_hit(row):
    """Project both boundaries of a full or joined query onto the target."""
    mode = row[0].split('.')[-1]
    if mode not in ('full','join'):
        raise ValueError('not a junction-spanning query')
    qlen, a, b, start, end, matches, mq = map(int, (row[1],row[2],row[3],row[7],row[8],row[9],row[11]))
    if row[4] not in ('-','+') or qlen < 2*WINDOW or (mode == 'join') != (qlen == 2*WINDOW):
        raise ValueError('invalid query interval or orientation')
    lo, hi = WINDOW, qlen-WINDOW
    if a > lo-50 or b < hi+50 or 'nn:i:0' not in row[12:]:
        return
    # Symmetric windows leave lo/hi unchanged when the query is reversed.
    if row[4] == '-':
        a,b = qlen-b, qlen-a
    cg, = [t[5:] for t in row[12:] if t.startswith('cg:Z:')]
    if not re.fullmatch(r'(?:[1-9]\d*[=XID])+',cg):
        raise ValueError('expected EQX CIGAR')
    q,t = a,start
    paired, same = [0]*3, [0]*3
    cuts = {lo:[],hi:[]}
    gaps = 0
    for length, operation in re.findall(r'(\d+)([=XID])',cg):
        for _ in range(int(length)):
            if q in cuts:
                cuts[q].append(t)
            if lo-60 <= q < hi+60:
                part = 0 if q < lo else 1 if q < hi else 2
                if operation in '=X':
                    paired[part] += 1
                    same[part] += operation == '='
                elif min(abs(q-lo),abs(q-hi)) <= 24:
                    gaps += 1
            q += operation != 'D'
            t += operation != 'I'
    if (q,t) != (b,end):
        raise ValueError('CIGAR disagrees with aligned span')
    if min(paired[0],paired[2]) < 40 or any(same[k] < .6*paired[k] for k in (0,2)):
        return
    if gaps > 12 or any(max(v)-min(v)>6 for v in cuts.values()):
        return
    x,y = [(max(cuts[k])+min(cuts[k]))//2 for k in (lo,hi)]
    if mode == 'full' and (paired[1] < .8*(hi-lo) or same[1] < .7*paired[1]
                           or not .75*(hi-lo) <= y-x <= 1.25*(hi-lo)):
        return
    if row[4]=='-':
        paired.reverse()
        same.reverse()
    return dict(mode=mode,contig=row[5],start=x,end=y,strand=row[4],mapq=mq,matched=matches,
                left_paired=paired[0],left_matches=same[0],right_paired=paired[2],
                right_matches=same[2],body_paired=paired[1],body_matches=same[1],
                body_length=hi-lo,boundary_gaps=gaps,primary='tp:A:P' in row[12:])


def primary(hits):
    candidates = [h for h in hits if h['primary'] and 30 <= h['mapq'] < 255]
    if not candidates:
        return 'NO_PRIMARY' if hits else 'NO_SPAN', None
    best = max(candidates,key=lambda h:h['matched'])
    if any(h['mode'] != best['mode'] for h in hits):
        return 'BOTH_FORMS', best
    if any(h['matched'] >= .90*best['matched'] and (
            (h['contig'],h['strand']) != (best['contig'],best['strand']) or distance(h,best)>25)
            for h in hits):
        return 'COMPETITOR', best
    return best['mode'], best


def resolve(cross, paf, locus, g, blast):
    if blast is not None:
        status,hit = select(blast.get((locus,g),[]))
    else:
        status,hit = primary(cross)
    record = dict(locus_id=locus, source=g, near=status)
    if hit is not None:
        record.update({k:v for k,v in hit.items() if k in HIT or k=='bits'})
    if status in ('full','join'):
        target = dict(hit, L_bp=SPAN, R_bp=SPAN)
        for side in 'LR':
            result = neighborhood(target,side,paf[locus,g,side])
            record[side] = result['status']
            record[side+'_reason'] = result['reason']
        verdicts = record['L'],record['R']
        if 'CONFLICT' in verdicts:
            status = 'DISTAL_CONFLICT'
        elif 'MISSING' in verdicts:
            status = 'DISTAL_MISSING'
        else:
            status = 'PASS'
    record['status'] = status
    return record


def reverse(seq):
    return seq.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]


def compatible(a,b,flanks):
    if a['mode'] != b['mode'] or a['contig'] != b['contig'] or distance(a,b)>25:
        return False
    x,y = flanks[a['source']], flanks[b['source']]
    if not x or not y or len(x) != len(y):
        raise ValueError('missing or mismatched flanking templates')
    if a['strand'] != b['strand']:
        y = reverse(y)
    return edit_distance(x,y) + .05*len(x) <= edit_distance(x,reverse(y))


def reconcile(evidence,flanks,annotations,known=None):
    """Require agreement from two species. Any ambiguity blocks the call."""
    for r in evidence:
        if r['status'] in BLOCK:
            return r['status'], None
    near = [r for r in evidence if r['status'] in ('PASS','DISTAL_MISSING')]
    if known and any(r['mode'] != 'join' or r['contig'] != known[0] or
                     max(abs(r['start']-known[1]),abs(r['end']-known[2])) > 25 for r in near):
        return 'HISTORICAL_CONFLICT',None
    for a,b in combinations(near,2):
        if not compatible(a,b,flanks):
            return 'SOURCE_CONFLICT',None
    hits = [r for r in near if r['status']=='PASS']
    if len({h['source'] for h in hits}) < 2:
        return 'ONE_SOURCE' if hits else 'NO_VALID_SOURCE',None
    n = sum(h['annotated'] for h in hits)
    if not n:
        return 'NO_ANNOTATED_SOURCE',None
    first = hits[0]
    state = 'J' if first['mode']=='join' else 'F'
    for hit in hits:
        a,b = hit['start'],hit['end']
        if state == 'J':
            a,b = a-1,b+1
        for x,y,label in annotations.get(hit['contig'],()):
            if a<y and b>x and (state=='J' or label.upper() not in first['families'].upper().split(',')):
                return 'ANNOTATION_CONFLICT',None
    return 'PASS', dict(locus_id=first['locus_id'],genome_id=first['genome_id'],
                        contig=first['contig'],start=median_low(h['start'] for h in hits),
                        end=median_low(h['end'] for h in hits),strand=first['strand'],state=state,
                        sources=','.join(h['source'] for h in hits),strong=int(n>=2),mask='.')


def project(panel,g,blast):
    distal, near = defaultdict(list),defaultdict(list)
    with gzip.open(panel/(g+'.paf.gz'),'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            locus,source,mode = row[0].split('.')
            if mode in ('L','R'):
                distal[locus,source,mode].append(row)
            elif blast is None:
                hit = paf_hit(row)
                if hit:
                    near[locus,source].append(hit)
    return distal, near


def run(args):
    if args.target and len(set(args.target)) != len(args.target):
        raise ValueError('duplicate target species')
    evidence = list(retained(args.dual))
    templates = records(args.panel/'templates.tsv')
    probes = read_fasta(args.panel/'templates.fa')
    occupied = {(r['locus_id'], g) for r in evidence for g in INGROUP if r[g]=='1'}
    if len(occupied)!=len(templates) or occupied != {(r['locus_id'],r['source']) for r in templates}:
        raise ValueError('template panel mismatch')
    annotated = {(r['locus_id'],r['source']):int(r['annotated']) for r in templates}
    if args.blast:
        panel = read_fasta(args.blast/'panel.fa')
        focus = {k.split('.')[0] for k in panel}
        expect = {k for k in probes if k.split('.')[0] in focus and k.split('.')[-1] in ('full','join')}
        if not focus or set(panel) != expect or any(panel[k] != probes[k] for k in panel):
            raise ValueError('BLAST panel disagrees with the declared source sequences')
        evidence = [r for r in evidence if r['locus_id'] in focus]
    bed = defaultdict(list)
    with args.bed.open() as stream:
        for chrom,x,y,_,_,_,label,_ in csv.reader(stream,delimiter='\t'):
            bed[chrom].append((int(x),int(y),label))
    audit, calls, matrix, historical, stats = [],[],[],[],[]
    for target in args.target or TARGETS:
        distal,near = project(args.panel,target,args.blast)
        blast = supports(args.blast/(target+'.tsv.gz')) if args.blast else None
        counts = Counter()
        for r in evidence:
            lid = r['locus_id']
            sources, flanks = [],{}
            for g in INGROUP:
                if r[g]!='1':
                    continue
                record = resolve(near[lid,g],distal,lid,g,blast)
                record.update(genome_id=target,annotated=annotated[lid,g],families=r['families'])
                sources.append(record)
                audit.append(record)
                flanks[g] = bytes(probes.get(f'{lid}.{g}.join',b''))
            known = coordinates(r).get(target)
            if known and r[target]!='0':
                raise ValueError('unexpected historical outgroup state')
            status,call = reconcile(sources,flanks,bed if target=='droAna2' else {},known)
            if call:
                calls.append(call)
            elif known and status not in BLOCK and 'CONFLICT' not in status:
                chrom,a,b = known
                historical.append(dict(locus_id=lid,genome_id=target,contig=chrom,start=a,end=b,
                                       strand='.',state='J',sources='alpha10',strong=0,mask='.'))
            matrix.append(dict(locus_id=lid,genome_id=target,families=r['families'],
                               historical='J' if known else '?',status=status,
                               accepted=call['state'] if call else '?',
                               sources=','.join(x['source'] for x in sources if x['status']=='PASS') or '.'))
            counts[call['state'] if call else '?'] += 1
            counts['strong'] += int(bool(call) and call['strong'])
            counts['conflicts'] += int(status in BLOCK or 'CONFLICT' in status)
        stats.append(dict(genome_id=target,full=counts['F'],joined=counts['J'],missing=counts['?'],
                          conflicts=counts['conflicts'],strong=counts['strong']))
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    write(out/'sources.tsv',['locus_id','genome_id','source','families','annotated','near',*HIT,
                             'bits','L','L_reason','R','R_reason','status'],audit)
    write(out/'audit.tsv',list(matrix[0]),matrix)
    write(out/'summary.tsv',list(stats[0]),stats)
    write(out/'calls.tsv',COLUMNS,calls)
    write(out/'with_prior.tsv',COLUMNS,calls+historical)
    write(out/'strong.tsv',COLUMNS,[r for r in calls if r['strong']])


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('panel','dual','bed','output','blast'):
        p.add_argument('--'+arg,type=Path,required=arg!='blast')
    p.add_argument('--target', action='append', choices=TARGETS)
    run(p.parse_args())

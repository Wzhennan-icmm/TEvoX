#!/usr/bin/env python3
"""Project homologous indel boundaries through intermediate references and local synteny."""
import argparse
from collections import defaultdict, Counter
import csv
from pathlib import Path
import re
from statistics import median_low
import subprocess
from tempfile import TemporaryDirectory

import tevox_locate as loc

VERSION = '0.5.0-alpha.19'
IDENTIFIER = re.compile(r'[a-zA-Z0-9][a-zA-Z0-9_.-]*')
COLUMNS = loc.CALL_COLUMNS + ('direct_sources','intermediates','bridge_groups','method')
# Distances from the near boundary of each allele, in query bases.
BANDS = (('inner',115,465,80,65), ('outer',535,None,110,220))


def check_name(name):
    if not name or not IDENTIFIER.fullmatch(name):
        raise ValueError('expected a simple genome, group or locus ID')
    return name


def joined(names):
    return ','.join(sorted(set(names))) or '.'


def rows(path, fields):
    with loc.stream(path) as stream:
        reader = csv.DictReader(stream,delimiter='\t')
        columns = reader.fieldnames or []
        if not set(fields) <= set(columns) or len(columns) != len(set(columns)):
            raise ValueError(f'invalid columns in {path}')
        for row in reader:
            if None in row or any(not row[k] or row[k].strip()!=row[k] for k in fields):
                raise ValueError(f'malformed row in {path} at line {reader.line_num}')
            yield row


def panel(args):
    direct, typical = loc.templates(args.templates)
    parents = defaultdict(dict)
    for lid,g,width in direct.values():
        parents[check_name(lid)][check_name(g)] = width
    sources = {g for _,g,_ in direct.values()}
    bridges, groups, via = {},{},{}
    if args.bridges:
        for row in rows(args.groups,['genome_id','group_id']):
            g = check_name(row['genome_id'])
            if g in sources or g in groups:
                raise ValueError('duplicate or circular intermediate genome '+g)
            groups[g] = check_name(row['group_id'])
        for row in rows(args.bridges,loc.CALL_COLUMNS):
            if row['mask'] != '.':
                continue
            if row.get('intermediates','.')!='.' or row.get('method') in ('MIXED','BRIDGE'):
                raise ValueError('a previously bridged placement cannot be an intermediate')
            g,lid = row['genome_id'],row['locus_id']
            name = lid+'.'+g
            original = row['sources'].split(',')
            a,b = int(row['start']),int(row['end'])
            if (lid not in parents or g not in groups or name in direct or name in via
                    or row['strand'] not in ['+','-'] or row['contig'] in ('.','?')
                    or not 0 <= a <= b or row['state'] != ('J' if a==b else 'F')
                    or len(original)<2 or len(set(original)) != len(original)
                    or not set(original) <= parents[lid].keys()
                    or not any(bool(parents[lid][s])==bool(b-a) for s in original)
                    or (b>a and abs(b-a-typical[lid]) > max(2,.2*typical[lid]))):
                raise ValueError('inconsistent, duplicate or circular bridge '+name)
            via[name] = lid,g,b-a
            bridges[lid,g] = set(original)
    return direct,via,typical,parents,groups,bridges


def refine(row, hit, flank, typical):
    """Reproject across small *off-centre* gaps in the boundary anchors.

    Only a single isolated 1–4 bp gap within either 16 bp flank qualifies.
    The central region remains untouched. Require paired bases between
    each gap and the homologous cut. Large central indels are never erased.
    """
    n,q0,q1,t,end = (int(row[i]) for i in (1,2,3,7,8))
    q,last = (q0,q1) if row[4]=='+' else (n-q1,n-q0)
    lo,hi = flank,n-flank
    cigar, = [s[5:] for s in row[12:] if s.startswith('cg:Z:')]
    gaps,exact,central = [],[],0
    for x,y,v,op,k in loc.steps(cigar,q,last,t,end):
        if op=='=' and x<hi+20 and y>lo-20:
            exact.append((x,y,v-x))
        if op not in 'ID' or y<lo-16 or x>hi+16:
            continue
        if k<=4 and (lo-16<=y<=lo-3 or hi+3<=x<=hi+16):
            gaps.append((x,y,k if op=='D' else -k))
        elif x<=hi+8 and y>=lo-8:
            central = max(k,central)
    if len(gaps)!=1:
        return hit
    a,b,shift = gaps[0]
    left = b <= lo-3
    # Do not shift through unaligned sequence next to the breakpoint.
    u,v = (b,lo) if left else (hi,a)
    if sum(max(0,min(y,v)-max(x,u)) for x,y,_ in exact)<2:
        return hit
    def corrected(start,stop,cut):
        support = []
        for x,y,d in exact:
            offset = d+cut
            if left and y<=a:
                offset += shift
            if not left and x>=b:
                offset -= shift
            support += [offset]*max(0,min(y,stop)-max(x,start))
        return loc.anchor(support)
    x = corrected(lo-20,lo-4,lo)
    y = corrected(hi+4,hi+20,hi)
    if x is None or y is None or not 0 <= x <= int(row[6]) or not 0 <= y <= int(row[6]):
        return hit
    if abs(y-x)<=2 and (hi>lo or central<=3):
        return dict(hit,start=(x+y)//2,end=(x+y)//2,state='J',refined=1)
    if (abs(y-x-typical)<=max(2,.2*typical) and
            hit['body_paired']>=.80*(hi-lo) and hit['body_matches']>=.65*(hi-lo)):
        return dict(hit,start=x,end=y,state='F',refined=1)
    return hit


def anchors(row, flank, source, run):
    """Generate oriented band anchors, including non-spanning alignments.

    Both query and target coordinates here are in target-forward order.
    Each band keeps its observed interval and the median exact-base offset.
    """
    n, q0, q1, t, end, mq = map(int,(row[i] for i in (1,2,3,7,8,11)))
    if not 30 <= mq < 255 or 'tp:A:P' not in row:
        return
    q,last = (q0,q1) if row[4]=='+' else (n-q1,n-q0)
    windows = []
    for band,near,far,min_width,limit in BANDS:
        far = far or flank
        for side,cut,a,b in [('L',flank,flank-far,flank-near),
                             ('R',n-flank,n-flank+near,n-flank+far)]:
            a,b = max(q,a),min(last,b)
            if b-a>=min_width:
                windows.append((band,side,cut,a,b,limit,[]))
    if not windows:
        return
    cigars = [tag[5:] for tag in row[12:] if tag.startswith('cg:Z:')]
    if len(cigars)!=1:
        raise ValueError('missing or duplicate EQX CIGAR')
    for x,y,v,op,length in loc.steps(cigars[0],q,last,t,end):
        if op!='=':
            continue
        for _,_,cut,a,b,_,runs in windows:
            if x < b and y > a:
                start,stop = max(a,x),min(y,b)
                runs.append((v-x+cut,stop-start,v-x+start,v-x+stop))
    for band,side,cut,a,b,limit,runs in windows:
        exact = sum(k[1] for k in runs)
        if exact < max(52,.57*(b-a)):
            continue
        half = (exact-1)//2
        for offset,count,_,_ in sorted(runs):
            half -= count
            if half < 0:
                break
        yield dict(source=source,run=run,side=side,band=band,contig=row[5],strand=row[4],
                   start=runs[0][2],end=runs[-1][3],projected=offset,limit=limit,
                   exact=exact,width=b-a,mapq=mq,
                   reach=cut-a if side=='L' else b-cut)


def chain(candidate, tiles, families):
    """Find a monotone outer/inner pair per side, allowing source switches."""
    bins = defaultdict(list)
    for tile in tiles:
        left = tile['side']=='L'
        pos = candidate['start' if left else 'end']
        delta = tile['projected']-pos
        tile['delta'] = delta
        ok = (tile['contig']==candidate['contig'] and tile['strand']==candidate['strand']
              and abs(delta)<=tile['limit'] and (tile['end']<=pos if left else tile['start']>=pos))
        tile['status'] = 'MATCH' if ok else 'CONFLICT'
        if ok:
            bins[tile['side'],tile['band']].append(tile)
    if any(t['status']=='CONFLICT' and t['mapq']>=40 for t in tiles):
        return 'SYNTENY_CONFLICT',[]
    pairs = []
    for side in 'LR':
        feasible = []
        for inner in bins[side,'inner']:
            for outer in bins[side,'outer']:
                sep = (inner['start']-outer['end'] if side=='L'
                       else outer['start']-inner['end'])
                if sep >= 0 and abs(inner['delta']-outer['delta'])<=190:
                    feasible.append((outer,inner))
        if not feasible:
            return 'MISSING_CHAIN_'+side,[]
        pairs.append(feasible)
    # Use the best path per distinct pair of sampling units. This keeps
    # repeated seed runs from changing either quorum or asymptotic cost.
    def rank(pair):
        return sum(t['exact']-abs(t['delta']) for t in pair)
    def best_pairs(choices):
        best = {}
        for pair in choices:
            key = tuple(families[t['source']] for t in pair)
            if key not in best or rank(pair)>rank(best[key]):
                best[key] = pair
        return best.values()
    left,right = map(best_pairs,pairs)
    best = None
    for l in left:
        for r in right:
            if len({families[t['source']] for t in l+r})<2:
                continue
            if best is None or rank(l+r)>rank(best):
                best = l+r
    if best is None:
        return 'SINGLE_CHAIN_SOURCE',[]
    return 'ACCEPT', [best[0],best[1],best[3],best[2]]


def close(h,call,limit=8):
    return (h['contig']==call['contig'] and h['strand']==call['strand']
            and all(h[k] is not None and abs(h[k]-call[k])<=limit for k in ('start','end')))


def extended(call, tiles, sources, flank):
    # If both sides end inside the central 75% of the query, a duplicated
    # local window can be indistinguishable from the orthologous locus.
    for t in tiles:
        if (t['band']=='outer' and t['source'] in sources and t['reach']*4>=3*flank
                and t['contig']==call['contig'] and t['strand']==call['strand']):
            pos = call['start' if t['side']=='L' else 'end']
            if (abs(t['projected']-pos)<=t['limit'] and
                    (t['end']<=pos if t['side']=='L' else t['start']>=pos)):
                return True
    return False


def evaluate(lid, spans, tiles, baseline, groups, bridges, parents, mask, flank=1200):
    """Accept the historical direct calls, or rescue fully corroborated chains."""
    reliable = [h for h in spans if h['primary'] and 40<=h['mapq']<255]
    specific = [h for h in reliable if h['state'] in ('F','J')]
    if baseline and not extended(baseline,tiles,baseline['sources'].split(','),flank):
        # Allow a longer intermediate alignment to establish the missing
        # context, but require the entire new path to pass in that case.
        baseline = None
    if baseline:
        # Existing direct calls keep their original provenance. Explicit
        # contrary evidence in another species' query still vetoes a call.
        contrary = [h for h in specific if h['route']=='B' and not close(h,baseline)]
        corroborated = {groups[h['source']] for h in specific
                        if h['route']=='B' and close(h,baseline)}
        # An isolated offset in a single intermediate reference is
        # diagnostic only when two other groups independently confirm
        # the direct position. It cannot supply evidence for a rescue.
        if (any(h['state']!=baseline['state'] for h in specific) or
                any(not close(h,baseline,40) for h in contrary) or
                (contrary and (len(contrary)!=1 or len(corroborated-{groups[contrary[0]['source']]})<2))):
            return 'BRIDGE_CONFLICT',None,[]
        if contrary:
            return 'DIRECT_OFFSET',dict(baseline,method='DIRECT',direct_sources=baseline['sources'],
                                        intermediates='.',bridge_groups='.'),[]
        return 'DIRECT',dict(baseline,method='DIRECT',direct_sources=baseline['sources'],
                             intermediates='.',bridge_groups='.'),[]
    if not specific:
        return 'NO_ALLELE',None,[]
    sources = {h['source'] for h in specific}
    units = {g:('B',groups[g]) if g in groups else ('D',g) for g in sources}
    if len(set(units.values())) < 2:
        return 'INSUFFICIENT_SOURCES',None,[]
    if len({(h['source'],h['run']) for h in reliable}) < len(reliable):
        return 'DUPLICATE_PRIMARY',None,[]
    state = specific[0]['state']
    if any(h['state']!=state for h in specific):
        return 'STATE_CONFLICT',None,[]
    if not loc.colocated(specific):
        return 'DISPLACED',None,[]
    if not any(h['native']==state for h in specific):
        return 'NO_NATIVE',None,[]
    def boundary(key):
        values = defaultdict(list)
        for h in specific:
            values[units[h['source']]].append(h[key])
        return median_low([median_low(v) for v in values.values()])
    call = dict(state=state,contig=specific[0]['contig'],strand=specific[0]['strand'],
                start=boundary('start'),end=boundary('end'),mask='.')
    if any(h['state'] not in ('?',state) or
           not close(h,call,5 if h['state']=='?' else 8) for h in spans):
        return 'COMPETITOR',None,[]
    if any(mask(h['contig'],h['start'],h['end']) for h in specific):
        return 'MASKED',None,[]
    mids = sources & groups.keys()
    direct = sources-mids
    original = direct.union(*(bridges[lid,g] for g in mids))
    if not any(bool(parents[lid][g])==(state=='F') for g in original):
        return 'NO_NATIVE_ORIGIN',None,[]
    tested = [t for t in tiles if t['source'] in sources]
    reason,path = chain(call,tested,units)
    if not path:
        return reason,None,[]
    if not extended(call,tested,sources,flank):
        return 'SHORT_CONTEXT',None,[]
    method = 'MIXED' if direct and mids else 'BRIDGE' if mids else 'SYNTENY'
    call.update(method=method,direct_sources=joined(direct),intermediates=joined(mids),
                bridge_groups=joined(groups[g] for g in mids),sources=joined(original),
                strong=int(all(len({units[h['source']] for h in specific if h['native']==v})>=2
                               for v in ('J','F'))))
    return method,call,path


def paths(args, output, direct, via, groups):
    runs = defaultdict(list)
    used = set()
    for values,kind in [(args.direct,'D'),(args.via,'B')]:
        for g,path in values:
            if path.resolve() in used:
                raise ValueError('each PAF can be used only once')
            used.add(path.resolve())
            runs[check_name(g)].append((path,kind))
    if not runs:
        raise ValueError('supply at least one target in --direct or --via')
    if set(runs) & ({s for _,s,_ in direct.values()} | groups.keys()):
        raise ValueError('target is already a source or an intermediate')
    if args.fasta:
        genomes = dict(args.fasta)
        ids = {g for _,g,_ in via.values()}
        if (len(genomes)!=len(args.fasta) or genomes.keys()!=ids | runs.keys() or
                len({p.resolve() for p in genomes.values()})!=len(genomes)):
            raise ValueError('supply distinct FASTAs for intermediates and targets')
        with TemporaryDirectory(dir=output) as tmp:
            q = Path(tmp)/'bridge.fa'
            loc.extract_queries([args.bridges],{g:genomes[g] for g in ids},args.flank,
                                q,output/'extraction.tsv')
            for g,inputs in sorted(runs.items()):
                paf = output/(g+'.bridge.paf')
                with paf.open('w') as f, paf.with_suffix('.log').open('w') as log:
                    if q.stat().st_size:
                        subprocess.run(['minimap2','-x','asm20','-k11','-w5','-m35','-n3','-s40',
                                        '-p0.5','-N5','-c','--eqx','-t',str(args.threads),
                                        genomes[g].resolve(),q],stdout=f,stderr=log,check=True)
                inputs.append((paf,'B'))
    return runs


def project(inputs, direct, via, typical, flank, mask):
    spans, tiles, distal = defaultdict(list),defaultdict(list),defaultdict(list)
    raw = defaultdict(list)
    for i,(path,kind) in enumerate(inputs,1):
        lookup = direct if kind=='D' else via
        with loc.stream(path) as f:
            for r in csv.reader(f,delimiter='\t'):
                if not r or r[0] not in lookup:
                    raise ValueError('unexpected query in '+str(path))
                lid,g,w = lookup[r[0]]
                h = loc.trace(r,w,typical[lid],flank)
                if h is not None:
                    h.update(source=g,run=i,route=kind,refined=0)
                    if kind=='D':
                        raw[lid].append(h)
                    spans[lid].append(refine(r,h,flank,typical[lid]) if h['state']=='?' else h)
                tiles[lid].extend(anchors(r,flank,g,i))
                if kind=='D' and 'tp:A:P' in r and 40<=int(r[11])<255:
                    distal[lid].append((g,r))
    originals, status = {},{}
    for lid in typical:
        reason,call = loc.decide(raw[lid], mask)
        if call:
            ids = call['sources'].split(',')
            checks = [dict(t,source=g) for g,row in distal[lid] if g in ids
                      for t in loc.distal(row,flank,call)]
            reason = loc.distal_reason(checks)
            if reason=='CALLED':
                originals[lid] = call
        status[lid] = reason
    return spans,tiles,originals,status


def run(args, output):
    direct,via,typical,parents,groups,bridges = panel(args)
    runs = paths(args,output,direct,via,groups)
    masks = dict(args.mask)
    if len(masks)!=len(args.mask) or masks.keys()-runs.keys():
        raise ValueError('unknown target or duplicate mask')
    with (output/'calls.tsv').open('w') as f, (output/'audit.tsv').open('w') as g, \
            (output/'anchors.tsv').open('w') as a, (output/'spans.tsv').open('w') as p:
        ids = ('locus_id','genome_id')
        calls = loc.table(f,COLUMNS)
        audit = loc.table(g,ids+('direct_status','decision','state','direct_spans','bridge_spans'))
        outer = loc.table(a,ids+tuple('source run side band contig strand start end projected limit exact width mapq reach delta status order'.split()))
        inner = loc.table(p,ids+('route','refined')+loc.HIT_COLUMNS)
        for target,inputs in sorted(runs.items()):
            mask = loc.mask_index(masks.get(target))
            spans,tiles,base,status = project(inputs,direct,via,typical,args.flank,mask)
            totals = Counter()
            for lid in sorted(typical):
                key = dict(locus_id=lid,genome_id=target)
                hits = spans[lid]
                result,call,path = evaluate(lid,hits,tiles[lid],base.get(lid),groups,bridges,parents,mask,args.flank)
                if call:
                    calls.writerow(dict(key,**call))
                    totals[result] += 1
                for h in hits:
                    inner.writerow(dict(key,**h))
                for i,t in enumerate(path,1):
                    t['order'] = i
                if call or path or result.startswith(('SHORT','SYNTENY','MISSING','SINGLE')):
                    for t in tiles[lid]:
                        outer.writerow(dict(key,**t))
                audit.writerow(dict(key,direct_status=status[lid],decision=result,
                                   state=call['state'] if call else '?',
                                   direct_spans=sum(h['route']=='D' for h in hits),
                                   bridge_spans=sum(h['route']=='B' for h in hits)))
            print(target,sum(totals.values()),dict(totals),flush=True)


def main():
    p = argparse.ArgumentParser(prog='tevox-bridge',description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--templates',action='append',type=Path,required=True)
    p.add_argument('--bridges',type=Path,help='verified tevox-locate calls for intermediates')
    p.add_argument('--groups',type=Path,help='intermediate genome_id and group_id TSV')
    p.add_argument('--direct',type=loc.named,action='append',default=[],metavar='TARGET=PAF',
                   help='direct ingroup EQX mappings to target, repeatable')
    q = p.add_mutually_exclusive_group()
    q.add_argument('--via',type=loc.named,action='append',default=[],metavar='TARGET=PAF',
                   help='intermediate EQX mappings to target, repeatable')
    q.add_argument('--fasta',type=loc.named,action='append',default=[],metavar='GENOME=FASTA',
                   help='map intermediate windows using these assemblies, repeat for each intermediate and target')
    p.add_argument('--mask',type=loc.named,action='append',default=[],metavar='TARGET=BED')
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--flank',type=int,default=1200)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    if not (bool(args.via or args.fasta)==bool(args.bridges)==bool(args.groups)):
        p.error('use --bridges and --groups with --via or --fasta')
    if args.threads<1 or args.flank<700 or args.output.exists():
        p.error('need positive threads, flank >=700 and a new output directory')
    try:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            stage = Path(tmp)/'results'
            stage.mkdir()
            run(args,stage)
            stage.rename(args.output)
    except (OSError,ValueError,TypeError,csv.Error,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()

#!/usr/bin/env python3
"""Check non-periodic interruptions shared across independent TE copies.

Input is a pre-oriented, pre-aligned panel. An independent block can
contribute at most one vote. Review only, no insertion or polarity calls.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from tevox_relic import VETO, write

VERSION = '0.5.0-alpha.22'
INPUT = 'locus_id sample block family role aligned'.split()
FIELDS = ('locus_id family width queries copies blocks overlap matching trials '
          'ascertainment original_n loci tests digest').split()
SUMMARY = ('locus_id family width queries copies blocks overlap matching lags '
           'min_shared min_replicates local_tail adjusted priority decision').split()
BASES = 'ACGT'


def convolve(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def distribution(size,pairs):
    """Exact match distribution for labelled permutations of carrier columns.

    Choose j slots with a given label, inject j matching columns into
    these slots, then permute all remaining columns. Each permutation
    with x matches is counted C(x,j) times. Invert this triangular system.
    """
    if (not 1<=size<=96 or len(pairs)>4 or any(a<=0 or b<=0 for a,b in pairs)
            or any(sum(z)>size for z in zip(*pairs))):
        raise ValueError('invalid phase counts')
    poly = [1]
    for a,b in pairs:
        poly = convolve(poly,[math.comb(a,i)*math.comb(b,i)*math.factorial(i)
                              for i in range(min(a,b)+1)])
    counts = [x*math.factorial(size-j) for j,x in enumerate(poly)]
    for j in reversed(range(len(counts))):
        for i in range(j):
            counts[i]-=counts[j]*math.comb(j,i)
    if min(counts)<0 or sum(counts)!=math.factorial(size):
        raise ArithmeticError('permutation mismatch')
    return counts


def periods(ref):
    """Average over all four possible template bases independently per phase."""
    # Log likelihood ratio to a uniform sequence, ignoring missing bases.
    scores = {}
    for k in range(1,min(12,len(ref)//2)+1):
        total = 0.
        for i in range(k):
            col = ref[i::k].replace('.','')
            total+=math.log(sum((4*.88)**col.count(b)*(.16)**(len(col)-col.count(b))
                                for b in BASES)/4)
        scores[k] = total
    high = max(scores.values())
    return [k for k,s in scores.items() if high>0 and high-s<=2+1e-10]


def consensus(seqs,minimum,unanimous=False):
    out = []
    for col in zip(*seqs):
        counts = Counter(x for x in col if x in BASES)
        total = sum(counts.values())
        base,n = counts.most_common(1)[0] if counts else ('.',0)
        ok = n==total if unanimous else 3*n>=2*total
        out.append(base if n>=minimum and ok else '.')
    return ''.join(out)


def measure(query,blocks,minimum=3):
    """One aligned carrier consensus tested against one fixed family panel."""
    ref = consensus(blocks,minimum) if blocks else '.'*len(query)
    observed = [i for i,(x,y) in enumerate(zip(ref,query)) if '.' not in (x,y)]
    hits = sum(ref[i]==query[i] for i in observed)
    trials = []
    for k in periods(ref):
        counts,shared = [],[]
        for j in range(k):
            idx = [i for i in observed if i%k==j]
            if not idx:
                continue
            x,y = (Counter(s[i] for i in idx) for s in (ref,query))
            pairs = sorted((x[b],y[b]) for b in x.keys() & y.keys())
            counts.append(','.join(map(str,[len(idx),*(z for p in pairs for z in p)])))
            # Define the modal label using the reference only.
            phase = ref[j::k].replace('.','')
            major,n = Counter(phase).most_common(1)[0]
            if 2*n>len(phase):
                shared.extend(i for i in idx if query[i]==ref[i]!=major)
        supporters = sum(sum(s[i]==query[i] for i in shared)>=2 for s in blocks)
        trials.append(f'{k}:{len(shared)}:{supporters}:'+('/'.join(counts) or '.'))
    return len(observed),hits,';'.join(trials) or '.'


def evaluate(width,blocks,overlap,hits,trials,minimum=3):
    if not 0<=hits<=overlap<=width or not 12<=width<=96:
        raise ValueError('inconsistent overlap')
    scores = {}
    for trial in ([] if trials=='.' else trials.split(';')):
        lag,raw,sup,encoded = trial.split(':')
        k,shared,n = int(lag),int(raw),int(sup)
        if (k in scores or not 1<=k<=min(12,width//2) or not 0<=shared<=hits
                or not 0<=n<=blocks or (shared<2 and n)):
            raise ValueError('invalid interruption support')
        dist,size = [1],0
        phases = [] if encoded=='.' else encoded.split('/')
        if len(phases)>k:
            raise ValueError('invalid number of phases')
        for phase in phases:
            m,*values = map(int,phase.split(','))
            if len(values)%2 or m>(width+k-1)//k:
                raise ValueError('invalid phase')
            dist = convolve(dist,distribution(m,list(zip(values[::2],values[1::2]))))
            size+=m
        if size!=overlap or hits>=len(dist) or not dist[hits]:
            raise ValueError('impossible match count')
        scores[k] = (sum(dist[hits:])/sum(dist),shared,n)
    p = max((s[0] for s in scores.values()),default=1.)
    dev = min((s[1] for s in scores.values()),default=0)
    rep = min((s[2] for s in scores.values()),default=0)
    if blocks<minimum:
        reason = 'FEW_BLOCKS'
    elif 4*overlap<3*width or 5*hits<4*overlap:
        reason = 'POOR_MATCH'
    elif not scores:
        reason = 'NO_PERIOD'
    elif dev<2 or rep<minimum:
        reason = 'NOT_REPLICATED'
    elif p>.01:
        reason = 'BACKGROUND'
    else:
        reason = 'PRIORITY'
    return ','.join(map(str,sorted(scores))) or '.',dev,rep,p,reason


def records(path,header):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        reader = csv.reader(f,delimiter='\t')
        if next(reader,None)!=header:
            raise ValueError('expected columns '+' '.join(header))
        for r in reader:
            if len(r)!=len(header) or any(not x or any(c.isspace() for c in x) for x in r):
                raise ValueError('malformed record')
            yield r


def collapse(rows):
    # A repeated assembly or multiple projections of the same block are
    # correlated even if their names differ. Resolve disagreements to missing.
    seen,groups = set(),defaultdict(list)
    lengths = set()
    for sample,block,family,role,aligned in rows:
        if (sample in seen or '.' in (sample,block) or role not in ('query','copy')
                or (role=='query' and family!='.') or set(aligned)-set('ACGTN-')):
            raise ValueError('invalid sequence, role, sample or block')
        seen.add(sample)
        groups[block].append((family,role,aligned))
        lengths.add(len(aligned))
    if len(lengths)!=1 or not 12<=min(lengths)<=96:
        raise ValueError('require equal alignment widths of 12..96')
    query,families,counts = [],defaultdict(list),Counter()
    for block,items in sorted(groups.items()):
        labels,roles,seqs = zip(*items)
        if len(set(roles))!=1:
            raise ValueError('carrier block also used as evidence at '+block)
        vote = consensus(seqs,1,True)
        if roles[0]=='query':
            query.append(vote)
            continue
        if any(x=='VETO' or VETO.search(x) for x in labels):
            tag = 'VETO'
        else:
            tag = labels[0] if len(set(labels))==1 else '.'
        if tag.upper().rstrip('+-') in ('UNKNOWN','PARTIAL','UNCLASSIFIED','.') or '#UNKNOWN' in tag.upper():
            tag='.'
        counts[tag]+=len(items)
        families[tag].append(vote)
    if len(query)<2:
        raise ValueError('need at least two distinct carrier blocks')
    return consensus(query,2,True),len(query),families,counts


def prepare(path,out,independent=False,panel_size=None):
    loci = defaultdict(list)
    for k,s,b,f,r,seq in records(path,INPUT):
        if k=='.':
            raise ValueError('missing locus ID')
        loci[k].append((s,b,f,r,seq.upper()))
    original = len(loci) if panel_size is None else panel_size
    if not loci or not len(loci)<=original<=10**9:
        raise ValueError('empty panel or original denominator too small')
    rows = []
    mode = 'external' if independent else 'selected'
    for k,data in sorted(loci.items()):
        q,n,families,counts = collapse(data)
        digest = hashlib.sha256(repr(sorted(data)).encode()).hexdigest()
        for label,blocks in sorted(families.items()) or [('.',[])]:
            rows.append([k,label,len(q),n,counts[label],len(blocks),*measure(q,blocks),
                         mode,original,len(loci),max(1,len(families)),digest])
    write(out/'features.tsv',FIELDS,rows)


def replay(out):
    loci,metadata = defaultdict(dict),set()
    for r in records(out/'features.tsv',FIELDS):
        k,f,width,n,m,b,ov,hits,trials,mode,orig,total,tests,digest = r
        width,n,m,b,ov,hits,orig,total,tests = map(int,(width,n,m,b,ov,hits,orig,total,tests))
        if (k=='.' or f in loci[k] or mode not in ('external','selected') or
                not 1<=total<=orig<=10**9 or not 1<=tests or n<2 or not 0<=b<=m or
                (b==0 and (m or f!='.' or tests!=1)) or (b<3 and (ov or trials!='.')) or
                len(digest)!=64 or set(digest)-set('0123456789abcdef') or
                (f!='VETO' and VETO.search(f))):
            raise ValueError('invalid family evidence at '+k)
        metadata.add((mode,orig,total))
        result = evaluate(width,b,ov,hits,trials)
        loci[k][f] = ((width,n,tests,digest),[width,n,m,b,ov,hits],result)
    if len(metadata)!=1:
        raise ValueError('mixed panels or missing evidence')
    mode,orig,total = metadata.pop()
    if len(loci)!=total:
        raise ValueError('incomplete panel')
    rows = []
    for k,fams in sorted(loci.items()):
        if len({a for a,b,c in fams.values()})!=1 or next(iter(fams.values()))[0][2]!=len(fams):
            raise ValueError('inconsistent family set at '+k)
        priorities = {f for f,(_,_,r) in fams.items() if r[-1]=='PRIORITY'}
        for f,(_,stats,(lags,dev,rep,p,reason)) in sorted(fams.items()):
            adjusted = min(1.,p*len(fams)*orig)
            signal = reason=='PRIORITY'
            if f=='VETO' or (signal and 'VETO' in priorities):
                reason = 'EXCLUDED'
            elif f=='.' and signal:
                reason = 'UNLABELLED'
            elif signal and len(priorities)>1:
                reason = 'COMPETING'
            elif signal and mode=='selected':
                reason = 'SELECTION_BIAS'
            elif signal:
                reason = 'COPY_REVIEW' if adjusted<=.05 else 'PANEL_BACKGROUND'
            rows.append([k,f,*stats,lags,dev,rep,f'{p:.10g}',f'{adjusted:.10g}',int(signal),reason])
    write(out/'summary.tsv',SUMMARY,rows)
    return Counter(row[-1] for row in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--panel',type=Path,help='aligned TSV or TSV.gz with '+' '.join(INPUT))
    src.add_argument('--replay',type=Path)
    p.add_argument('--panel-size',type=int,help='number of original loci before any selection')
    p.add_argument('--independent',action='store_true',
                   help='only for copy placement and alignment independent of focal matches')
    p.add_argument('--output',type=Path,required=True)
    a = p.parse_args()
    if a.replay and (a.independent or a.panel_size is not None):
        p.error('replay cannot change evidence or multiplicity')
    try:
        if a.output.exists():
            raise ValueError('use a new output directory')
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=a.output.parent) as t:
            dest = Path(t)/'derived'
            dest.mkdir()
            if a.replay:
                shutil.copyfile(a.replay/'features.tsv',dest/'features.tsv')
            else:
                prepare(a.panel,dest,a.independent,a.panel_size)
            counts = replay(dest)
            dest.rename(a.output)
        print('Copy evidence for review only.',dict(counts))
    except (ValueError,OSError,csv.Error) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()

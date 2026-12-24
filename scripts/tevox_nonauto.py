#!/usr/bin/env python3
"""Review dispersed, short repeat families without a positive TE-reference match.

Panel coordinates are genomic, zero-based and half-open. All three sequence
fields must already be oriented to the probe. Both carriers are withheld
from independent-copy statistics. A review is never a phylogenetic call.
"""
import argparse
from collections import Counter, defaultdict
import csv
from difflib import SequenceMatcher
import gzip
import math
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from tevox_relic import identifier, write, VETO

VERSION = '0.5.0-alpha.21'
PANEL = ('locus_id sample assembly contig start end strand role left body right block '
         'label host veto saturated').split()
META = [x for x in PANEL if x not in ('left','body','right')]
FEATURES = META + 'component quality similarity internal architecture duplications local'.split()
SUMMARY = ('locus_id copies separate eligible anonymous host_blocks veto_blocks partial_blocks '
           'annotated_blocks carrier_warning saturated architecture shift tsd_bp tsd_blocks '
           'terminal_blocks raw_p adjusted_p disposition').split()
CONSENSUS = 'locus_id shift width sites resolved inverted copies_matching carriers_matching'.split()
SHIFT = range(-2,3)
WIDTH = range(2,11)
BASES = set('ACGT')
CONTEXT = re.compile(r'(?:^|[#/])(LTR|LINE|RC|Retroposon|Helitron)(?:$|[/_-])',re.I)


def rc(x):
    return x.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


def simple(seq):
    if len(seq)<3 or set(seq)-BASES:
        return True
    n = len(seq)-1
    counts = Counter(seq[i:i+2] for i in range(n))
    if math.log2(n)-sum(v*math.log2(v) for v in counts.values())/n < 2.7:
        return True
    return any(4*sum(a==b for a,b in zip(seq,seq[k:]))>=3*(len(seq)-k)
               for k in range(1,min(12,len(seq)//3)+1))


def coding(seq):
    if len(seq)<450:
        return False
    for s in (seq,rc(seq)):
        for start in range(3):
            run = 0
            for i in range(start,len(s)-2,3):
                run = 0 if s[i:i+3] in ('TAA','TAG','TGA') else run+1
                if run>=150:
                    return True
    return False


def quality(r):
    t = r['body']
    if not 30<=len(t)<=650:
        return 'LENGTH'
    if set(r['left'][-120:]+t+r['right'][:120])-BASES:
        return 'GAP'
    if simple(t):
        return 'REPEAT'
    if coding(t):
        return 'ORF'
    return 'PASS'


def identity(a,b):
    n = max(len(a),len(b))
    if min(len(a),len(b))<.85*n:
        return 0
    if len(a)==len(b):
        return sum(x==y for x,y in zip(a,b))/n
    return sum(t.size for t in SequenceMatcher(None,a,b,autojunk=False).get_matching_blocks())/n


def interior(x):
    k = min(10,len(x)//4)
    return {x[i:i+8] for i in range(k,len(x)-k-7)}


def architecture(t):
    flags = 0
    if sum(x==y for x,y in zip(t[:10],rc(t[-10:])))>=9:
        flags |= 1
    if t.endswith('A'*8):
        flags |= 2
    if t.startswith('T'*8):
        flags |= 4
    return flags


def ends(r):
    left,body,right = r['left'][-120:],r['body'],r['right'][:120]
    seq = left+body+right
    arch,dup,background = [],[],[]
    for d in SHIFT:
        x,y = 120+d,120+d+len(body)
        arch.append(str(architecture(seq[x:y])))
        dup.append(sum(1<<(k-2) for k in WIDTH if seq[x-k:x]==seq[y:y+k]))
    # Use all pairs of local k-mers away from the tested junctions.
    for k in WIDTH:
        n = 109-k
        a = Counter(left[i:i+k] for i in range(n))
        b = Counter(right[12+i:12+i+k] for i in range(n))
        background.append(sum(c*b[w] for w,c in a.items()))
    return ''.join(arch),','.join(map(str,dup)),','.join(map(str,background))


def components(rows):
    """Collapse redundant loci and duplicated host segments, before filtering."""
    root = {r['sample']:r['sample'] for r in rows}
    def find(u):
        while u!=root[u]:
            root[u]=root[root[u]]
            u=root[u]
        return u
    def union(u,v):
        a,b=find(u),find(v)
        root[max(a,b)] = min(a,b)
    owner,coords = {},defaultdict(list)
    signatures = defaultdict(set)
    for r in rows:
        s = r['sample']
        union(s,owner.setdefault(r['block'],s))
        coords[r['assembly'],r['contig']].append((int(r['start']),int(r['end']),s))
        common = []
        for side in ('left','right'):
            f = r[side][-120:] if side=='left' else r[side][:120]
            same = set()
            for i in range(len(f)-14):
                word = f[i:i+15]
                if len(set(word))<3 or 'N' in word:
                    continue
                g = signatures[side,min(word,rc(word))]
                same.update(g)
                g.add(s)
            common.append(same)
        for other in common[0]&common[1]:
            union(s,other)
    for group in coords.values():
        last,prev = -50001,None
        for a,b,s in sorted(group):
            if a-last<=50000:
                union(s,prev)
            last,prev=max(last,b),s
    return {u:find(u) for u in root}


def read(path,fields):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        t=csv.DictReader(f,delimiter='\t')
        if t.fieldnames!=fields:
            raise ValueError('expected columns '+' '.join(fields))
        for r in t:
            if None in r or not all(r.values()):
                raise ValueError('malformed table')
            yield r


def validate(r):
    if (not all(identifier(r[x]) for x in ('locus_id','sample','assembly','contig','block'))
            or r['role'] not in ('carrier','copy') or r['strand'] not in ('+','-')
            or not 0<=int(r['start'])<int(r['end'])
            or any(r[x] not in ('0','1') for x in ('host','veto','saturated'))):
        raise ValueError('invalid metadata at '+r['locus_id'])


def measure(path,out):
    groups=defaultdict(list)
    seen=set()
    for r in read(path,PANEL):
        validate(r)
        for c in ('left','body','right'):
            r[c]=r[c].upper()
            if set(r[c])-set('ACGTN'):
                raise ValueError('invalid DNA at '+r['sample'])
        if (min(len(r['left']),len(r['right']))<120 or
            int(r['end'])-int(r['start'])!=len(r['body']) or
            (r['locus_id'],r['sample']) in seen):
            raise ValueError('invalid flanks, coordinates or duplicate sample at '+r['sample'])
        seen.add((r['locus_id'],r['sample']))
        groups[r['locus_id']].append(r)
    profile=[]
    with gzip.open(out/'features.tsv.gz','wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(FEATURES)
        for key,rows in sorted(groups.items()):
            probes=[r['body'] for r in rows if r['role']=='carrier']
            if len(probes)!=2:
                raise ValueError('need exactly two carriers at '+key)
            union=components(rows)
            measured=[]
            pair=identity(*probes) if max(map(len,probes))<=650 else 0.
            for r in sorted(rows,key=lambda x:x['sample']):
                status=quality(r)
                sim,core=pair,1
                if r['role']=='copy':
                    s=r['body']
                    words=interior(s)
                    matches=[(identity(p,s),bool(words & interior(p))) for p in probes
                             if max(len(p),len(s))<=650]
                    sim=max((m for m,c in matches),default=0.)
                    core=int(any(m>=.7 and c for m,c in matches))
                feats=ends(r) if status=='PASS' else ('.',)*3
                record=[*(r[x] for x in META),union[r['sample']],status,repr(sim),str(core),*feats]
                w.writerow(record)
                x=dict(zip(FEATURES,record))
                if status=='PASS':
                    x.update(dup=list(map(int,feats[1].split(','))),local_n=list(map(int,feats[2].split(','))))
                    x['raw']=r
                measured.append(x)
            summarize(key,measured,len(groups),measurements=profile)
    write(out/'consensus.tsv',CONSENSUS,profile)


def tail(ps,n):
    """Poisson-binomial probability of at least n independent successes."""
    if n<=0: return 1.
    dist=[1.]+[0.]*n
    for p in ps:
        dist[n]+=dist[n-1]*p
        for j in range(n-1,0,-1):
            dist[j]=dist[j]*(1-p)+dist[j-1]*p
        dist[0]*=1-p
    return min(1.,dist[n])


def consensus_evidence(key,carriers,hits,d,k):
    # The terminal consensus is formed only among independent copies.
    def termini(r):
        t=r['raw']
        s=t['left'][-120:]+t['body']+t['right'][:120]
        a=120+d
        b=a+len(t['body'])
        return s[a:a+10]+s[b-10:b]
    copies=[termini(r) for r in hits]
    consensus=''
    for col in zip(*copies):
        base,n=Counter(col).most_common(1)[0]
        consensus+=base if 5*n>=3*len(col) else 'N'
    def shared(t):
        return sum(a==b for a,b in zip(t,consensus))>=14
    def inverted(t):
        return sum(a==b and a!='N' for a,b in zip(t[:10],rc(t[-10:])))
    supported=sum(shared(termini(r)) and inverted(termini(r))>=6 for r in carriers)
    return [key,d,k,len(hits),20-consensus.count('N'),inverted(consensus),sum(map(shared,copies)),supported]


def evidence(key,carriers,blocks,pooled,measurements):
    trials=[]
    for j,d in enumerate(SHIFT):
        for k in WIDTH:
            hits=[r for r in blocks if r['dup'][j] & (1<<(k-2))]
            if len(hits)<3:
                continue
            valid=[]
            for bit,name in ((1,'INVERTED'),(2,'TAIL_A'),(4,'TAIL_T')):
                n=sum(bool(int(r['architecture'][j])&bit) for r in hits)
                if n>=2 and any(int(r['architecture'][j])&bit for r in carriers):
                    valid.append((n,name))
            if measurements is not None:
                measurements.append(consensus_evidence(key,carriers,hits,d,k))
            if pooled is not None:
                site_count,resolved,tir,matched,confirmed=pooled.pop((key,d,k))
                if (site_count!=len(hits) or not 0<=resolved<=20 or not 0<=tir<=10 or
                        not 0<=matched<=site_count or not 0<=confirmed<=2):
                    raise ValueError('invalid pooled evidence at '+key)
                if resolved==20 and tir>=9 and matched>=2 and confirmed and not valid:
                    valid.append((matched,'INVERTED'))
            if valid:
                n,name=max(valid)
                ps=[(1+r['local_n'][k-2])/(1+(109-k)**2) for r in blocks]
                trials.append((tail(ps,len(hits)),-len(hits),-n,abs(d),d,-k,name))
    if trials:
        p,neg,ends_n,_,d,kw,name=min(trials)
        return [name,d,-kw,-neg,-ends_n,p]
    return ['.','.','.',0,0,1.]


def flags(rows):
    found=set()
    for r in rows:
        if r['host']=='1':found.add('HOST')
        if r['veto']=='1' or VETO.search(r['label']):found.add('VETO')
        if r['label']=='PARTIAL' or CONTEXT.search(r['label']):found.add('CONTEXT')
    return found


def summarize(key,rows,size,pooled=None,measurements=None):
    carriers=[r for r in rows if r['role']=='carrier']
    if len(carriers)!=2:
        raise ValueError('carrier group missing at '+key)
    source={r['component'] for r in carriers}
    sites=defaultdict(list)
    for r in rows:
        if r['component'] not in source:
            sites[r['component']].append(r)
    bad=flags([r for r in rows if r['component'] in source])
    bad.update(r['quality'] for r in carriers if r['quality']!='PASS')
    if min(float(r['similarity']) for r in carriers)<.65:
        bad.add('DIVERGENT')
    if len({(r['assembly'],r['contig'],r['start'],r['end']) for r in carriers})<2:
        bad.add('DUPLICATE')
    saturated=any(r['saturated']=='1' for r in rows)
    counts=Counter()
    chosen=[]
    named=0
    for block,group in sorted(sites.items()):
        exclusions=flags(group)
        counts.update(exclusions)
        if exclusions:continue
        viable=[r for r in group if r['quality']=='PASS' and float(r['similarity'])>=.7 and r['internal']=='1']
        if not viable:continue
        named+=any(r['label']!='.' for r in group)
        # Pick by body identity without looking at end scores or duplication.
        chosen.append(min(viable,key=lambda r:(-float(r['similarity']),r['sample'])))
    result=['.','.','.',0,0,1.]
    if bad:
        call='CARRIER_STOP'
    elif saturated:
        call='SATURATED'
    elif len(chosen)<3:
        call='FEW_BLOCKS'
    else:
        result=evidence(key,carriers,chosen,pooled,measurements)
        call='BODY_ONLY' if result[0]=='.' else 'STRUCTURE_ONLY'
    p=result.pop()
    adjusted=min(1.,p*len(SHIFT)*len(WIDTH)*size)
    if call=='STRUCTURE_ONLY' and adjusted<=.05:
        annotated=named or any(r['label']!='.' for r in carriers)
        if result[0]=='INVERTED':
            call='ANNOTATED_REVIEW' if annotated else 'INVERTED_REVIEW'
        else:
            call='TAIL_REVIEW'
    return [key,len(rows)-2,len(sites),len(chosen),len(chosen)-named,counts['HOST'],
            counts['VETO'],counts['CONTEXT'],named,','.join(sorted(bad)) or '.',int(saturated),
            *result,format(p,'.9g'),format(adjusted,'.9g'),call]


def families(out,groups,results):
    keys=[r[0] for r in results if r[-1].endswith('_REVIEW')]
    roots={k:k for k in keys}
    def root(k):
        while roots[k]!=k:
            k=roots[k]
        return k
    intervals=defaultdict(list)
    for k in keys:
        for r in groups[k]:
            intervals[r['assembly'],r['contig']].append((int(r['start']),int(r['end']),k))
    for loci in intervals.values():
        prev=[]
        for a,b,k in sorted(loci):
            prev=[(x,y,q) for x,y,q in prev if y>a]
            for x,y,q in prev:
                if 2*(min(b,y)-a)>=max(y-x,b-a):
                    lo,hi=sorted((root(k),root(q)))
                    roots[hi]=lo
            prev.append((a,b,k))
    write(out/'families.tsv',['locus_id','component'],([k,root(k)] for k in keys))


def replay(path,out):
    groups=defaultdict(list)
    seen=set()
    for r in read(path,FEATURES):
        validate(r)
        name=(r['locus_id'],r['sample'])
        if (name in seen or not identifier(r['component']) or not 0<=float(r['similarity'])<=1 or
            r['internal'] not in ('0','1') or r['quality'] not in ('LENGTH','GAP','REPEAT','ORF','PASS')):
            raise ValueError('invalid copy feature at '+r['sample'])
        seen.add(name)
        if r['quality']=='PASS':
            r['local_n']=list(map(int,r['local'].split(',')))
            r['dup']=list(map(int,r['duplications'].split(',')))
            if (not re.fullmatch('[0-7]{5}',r['architecture']) or len(r['local_n'])!=9 or
                any(not 0<=n<=(109-k)**2 for n,k in zip(r['local_n'],WIDTH)) or
                len(r['dup'])!=5 or any(not 0<=m<512 for m in r['dup'])):
                raise ValueError('invalid end feature at '+r['sample'])
        elif any(r[x]!='.' for x in ('architecture','local','duplications')):
            raise ValueError('unexpected end evidence')
        groups[name[0]].append(r)
    if not groups: raise ValueError('empty panel')
    results=[summarize(k,rows,len(groups)) for k,rows in sorted(groups.items())]
    write(out/'summary.tsv',SUMMARY,results)
    pooled={}
    for r in read(out/'consensus.tsv',CONSENSUS):
        k=(r['locus_id'],int(r['shift']),int(r['width']))
        if k in pooled:raise ValueError('duplicate terminal consensus')
        pooled[k]=[int(r[f]) for f in CONSENSUS[3:]]
    try:
        alt=[summarize(k,rows,len(groups),pooled) for k,rows in sorted(groups.items())]
    except KeyError as error:
        raise ValueError('incomplete terminal consensus') from error
    if pooled:raise ValueError('unexpected consensus')
    write(out/'pooled.tsv',SUMMARY,alt)
    families(out,groups,alt)
    return Counter(r[-1] for r in results)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    choice=p.add_mutually_exclusive_group(required=True)
    choice.add_argument('--panel',type=Path,help='oriented TSV[.gz] with '+' '.join(PANEL))
    choice.add_argument('--replay',type=Path,help='saved feature directory')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    try:
        if args.output.exists() or args.output.is_symlink():raise ValueError('use a new output directory')
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out=Path(tmp)/'results'
            out.mkdir()
            if args.panel:
                measure(args.panel,out)
            else:
                shutil.copyfile(args.replay/'consensus.tsv',out/'consensus.tsv')
                shutil.copyfile(args.replay/'features.tsv.gz',out/'features.tsv.gz')
            counts=replay(out/'features.tsv.gz',out)
            out.rename(args.output)
        print('Conditional family review only.',dict(counts))
    except (OSError,ValueError,EOFError,csv.Error) as e:
        p.error(str(e))


if __name__=='__main__':
    main()

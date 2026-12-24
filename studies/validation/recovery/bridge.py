"""Reciprocal host-anchor bounds and structural context for the MARINA locus."""
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import re
import sys
from bridge_measure import write
from bridge_inner import OTHER

NEXT = ['biarmipes','suzukii','takahashii']
FAR = NEXT+OTHER
NEAR = ['droSim1','droSec1']
LONG = ['droYak2','droEre1']
AXIS = 'dm6'
PIVOT = 2998
WINDOW = 8


def runs(r):
    x,y = int(r['q_start']),int(r['t_start'])
    steps = 0
    ops = r['operations']
    if not re.fullmatch(r'(?:[1-9][0-9]*[=XID])+',ops):
        raise ValueError('invalid operations')
    local = []
    for size,op in re.findall(r'(\d+)([=XID])',ops):
        n = int(size)
        steps+=n
        if op in '=X':
            for _ in range(n):
                local.append(int(op=='='))
                if len(local)>WINDOW:
                    local.pop(0)
                if len(local)==WINDOW and sum(local)>=6:
                    yield x-3,y-3
                x+=1
                y+=1
        else:
            local = []
            if op=='I':
                y+=n
            else:
                x+=n
    if (steps,x,y)!=tuple(int(r[k]) for k in ('span','q_end','t_end')):
        raise ValueError('inconsistent alignment')


def reciprocals(rows,span):
    db = defaultdict(dict)
    for r in rows:
        if int(r['span'])<span or float(r['identity'])<68:
            continue
        m = db[r['query'],r['subject']]
        for x,y in runs(r):
            if 1000<=x<=7800 and 1000<=y<=7800:
                m[x] = y if m.get(x,y)==y else None
    result = defaultdict(dict)
    for (q,t),m in db.items():
        back = db.get((t,q),{})
        result[q,t] = {x:y for x,y in m.items() if y is not None and back.get(y)==x}
    return result


def direct(m,t):
    # The near simulans group counts once. Its members must not contradict
    # one another or the direct dm6 projection where they can be aligned.
    direct = m[AXIS,t]
    donors = [g for g in NEAR if g!=t]
    accepted = {}
    for x,y in direct.items():
        other = {m[g,t].get(m[AXIS,g].get(x)) for g in donors}-{None}
        if other=={y}:
            accepted[x]=y
    return accepted


def indirect(m,origin,t):
    # Only accept routes where every link is reciprocal. Require agreement
    # with any direct hit, including one without simulans-group support.
    votes = defaultdict(set)
    for s in FAR:
        if s==t:
            continue
        to_target = m[s,t]
        for x,y in origin[s].items():
            z = to_target.get(y)
            if z is not None:
                votes[x].add(z)
    result = {}
    for x,values in votes.items():
        if len(values)!=1:
            continue
        y, = values
        if m[AXIS,t].get(x,y)!=y:
            continue
        if any(m[g,t].get(m[AXIS,g].get(x),y)!=y for g in NEAR):
            continue
        result[x]=y
    return result


def bracket(mapping,p):
    # Use complete eight-base blocks lying entirely outside the cut.
    left = max((x for x in mapping if x+4<=p),default=None)
    right = min((x for x in mapping if x-4>=p),default=None)
    x,y = (left+4,mapping[left]+4) if left is not None else (None,None)
    u,v = (right-4,mapping[right]-4) if right is not None else (None,None)
    return x,u,y,v


def diagnose(mapping,p):
    l,r,a,b = bracket(mapping,p)
    if l is None or r is None:
        status = 'ONE_SIDED'
    elif a>b:
        status = 'CROSSED'
    elif l!=p or r!=p:
        status = 'UNRESOLVED'
    elif b!=a:
        status = 'INTERRUPTED'
    elif any(mapping.get(p+i)!=a+i for i in (-12,0,12)):
        status = 'UNSTABLE'
    else:
        status = 'CONTIGUOUS'
    return [l,r,a,b,None if l is None or r is None else r-l,
            None if a is None or b is None else b-a,status]


def annotate(r,y):
    if y is None:
        return '.'
    return int(r['a'])+y if r['strand']=='+' else int(r['b'])-y


def derive(src,out):
    with (src/'outer.tsv').open() as f:
        windows = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    if set(windows)!={AXIS,*FAR,*LONG,*NEAR}:
        raise ValueError('window mismatch')
    with gzip.open(src/'align.tsv.gz','rt') as f:
        raw = list(csv.DictReader(f,delimiter='\t'))
    rows,markers = [],[]
    for span in [400,180]:
        maps = reciprocals(raw,span)
        origin = {t:direct(maps,t) for t in FAR+LONG+NEAR}
        for t in origin:
            r = windows[t]
            bridge = indirect(maps,origin,t)
            union = {**origin[t],**bridge}
            for tag,edges in [('direct',origin[t]),('bridge',bridge),('combined',union)]:
                result = diagnose(edges,PIVOT)
                coords = [annotate(r,y) for y in result[2:4]]
                if r['strand']=='-':
                    coords.reverse()
                rows.append([span,t,tag,r['contig'],r['strand'],*coords,
                             *[x if x is not None else '.' for x in result]])
            if t in FAR:
                for site in (1950,2460,3750):
                    result = diagnose(union,site)
                    markers.append([span,t,site,*[x if x is not None else '.' for x in result]])
    fields = 'dm_left dm_right target_left target_right dm_span target_span status'.split()
    write(out/'brackets.tsv','min_hsp target route contig strand start end'.split()+fields,rows)
    write(out/'markers.tsv','min_hsp target landmark'.split()+fields,markers)


def classify(r,c,a,b,z):
    if c!=r['contig']:
        return 'OTHER_CONTIG','.'
    d = int(r['expected_left'])
    gap = max(0,a-d,d-b)
    if gap>45000:
        code = 'DISTANT'
    elif gap<12000:
        code = 'LOCAL'
    else:
        code = 'OUTSIDE'
    return code+('_SAME' if r['strand']==z else '_FLIPPED'),gap


def returns(src,out):
    from bridge_return import tables
    win,hits = tables(src)
    best = defaultdict(list)
    with (src/'return.tsv').open() as f:
        for line in f:
            q,c,x,y,l,r,bits,pct,n,e = line.split()
            if int(n)<150:
                continue
            a,b = int(l),int(r)
            best[q].append((float(bits),c,min(a,b)-1,max(a,b),'+' if a<=b else '-'))
    evidence = {(t,k):(c,a,b,z) for t,k,c,a,b,z in hits}
    result = []
    axis = int(win[AXIS]['a'])
    probes = {'left':(1100,2750),'in':(3400,5450),'out':(6550,12300)}
    for t in FAR:
        for k,(x,y) in probes.items():
            if (t,k) not in evidence:
                result.append([t,k,*['.']*4,'NO_HIT',*['.']*8])
                continue
            c,a,b,z = evidence[t,k]
            cls,gap = classify(win[t],c,a,b,z)
            rev = sorted(best[t+'_'+k],reverse=True)
            if rev:
                score,rc,ra,rb,rz = rev[0]
                overlap = max(0,min(rb,y+axis)-max(ra,x+axis))
                ok = (rc==win[AXIS]['contig'] and rz=='+' and overlap>=150 and
                      2*overlap>=rb-ra and not any(s>=.9*score and
                      (alt!=rc or strand!=rz or min(rb,end)<=max(ra,start))
                      for s,alt,start,end,strand in rev[1:]))
                extra = [rc,ra,rb,rz,score,overlap,'RETURN' if ok else 'UNCERTAIN']
            else:
                extra = ['.']*6+['NO_RETURN']
            result.append([t,k,c,a,b,z,cls,gap,*extra])
    fields = ('target probe contig start end strand location distance return_contig return_start '
              'return_end return_strand bits overlap check').split()
    write(out/'flanks.tsv',fields,result)


def screen(src,out):
    names = ['raw','veto','copies','body']
    calls,done = defaultdict(list),set()
    with (src/'bodies.tsv').open() as f:
        for line in f:
            name,dust,*row = line.split()
            if row==['DONE']:
                done.add((name,dust))
                continue
            t,s,l,r,a,b,score,pct,n,e = row
            calls[t,name,dust].append((float(score),s,n,pct,e))
    if done!={(k,d) for k in names for d in ('yes','no')}:
        raise ValueError('incomplete TE scans')
    result = []
    for t in FAR:
        for k in names:
            for dust in ('yes','no'):
                hits = calls[t,k,dust]
                result.append([t,k,dust,len(hits),*(max(hits) if hits else ['.']*5)])
    write(out/'annotation.tsv','target library dust hsps best_bits reference length identity e'.split(),result)


def alternate(src,out):
    from bridge_remote import EXTRA
    with (src/'outer.tsv').open() as f:
        win = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    hits,done = defaultdict(list),set()
    with (src/'alternate.tsv').open() as f:
        for line in f:
            if line.strip().endswith('DONE'):
                done.add(line.split()[0])
                continue
            t,q,c,x,y,l,r,bits,pct,n,e = line.split()
            a,b = int(l),int(r)
            hits[t,q].append((float(bits),c,min(a,b)-1,max(a,b),'+' if a<b else '-',int(n)))
    if done!=set(EXTRA):
        raise ValueError('incomplete alternate search')
    rows = []
    for t in EXTRA:
        for q in ['left','ficusphila']:
            hsps = hits[t,q]
            if hsps:
                bits,c,x,y,z,n = max(hsps)
                call,d = classify(win[t],c,x,y,z)
                rows.append([t,q,len(hsps),c,x,y,z,n,bits,call])
            else:
                rows.append([t,q,0,*['.']*6,'NO_HIT'])
    write(out/'extra.tsv','target probe hsps contig start end strand length bits location'.split(),rows)


def main(src,out):
    out.mkdir()
    derive(src,out)
    returns(src,out)
    screen(src,out)
    alternate(src,out)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))

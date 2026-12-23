"""Local order and alternative-hit audit for two disjoint return windows."""
from statistics import median_low
import tevox_reciprocal as ret
from tevox_locate import steps


def read_window(h,side,near):
    """Represent a half-window by its exact paired bases in the source assembly."""
    n = int(h[1])
    if (n != ret.SIZE or h[4] not in ('+','-') or side not in ('L','R')
            or not 0 <= int(h[2]) < int(h[3]) <= n
            or not 0 <= int(h[7]) < int(h[8]) <= int(h[6])
            or not 0 <= int(h[9]) <= int(h[10]) or not 0 <= int(h[11]) <= 255):
        raise ValueError('bad return PAF coordinate')
    # A left window approaches the breakpoint as query index increases.
    # In an inverted alignment its oriented coordinates run the other way.
    upstream = (side=='L') == (h[4]=='+')
    cut = n+ret.INSET if upstream else -ret.INSET
    a,b = (n//2,n) if upstream==near else (0,n//2)
    q,last = int(h[2]),int(h[3])
    if h[4]=='-':
        q,last = n-last,n-q
    if q>=b or last<=a:
        return None
    cigar, = (s[5:] for s in h[12:] if s.startswith('cg:Z:'))
    exact, covered = [], 0
    first = final = None
    for x,y,t,op,width in steps(cigar,q,last,int(h[7]),int(h[8])):
        if op=='D':
            if a<x<b:
                covered += width
            continue
        length = min(y,b)-max(x,a)
        if length<=0:
            continue
        covered += length
        if op=='=':
            start = t+max(x,a)-x
            if first is None:
                first=start
            final = start+length
            exact.extend([t-x+cut]*length)
    if covered<200 or len(exact)<.60*covered:
        return None
    return dict(contig=h[5],strand=h[4],matches=len(exact),columns=covered,
                first=first,last=final,mq=int(h[11]),projected=median_low(exact),
                upstream=upstream)


def window(hits,side,near,row,source):
    candidates = [read_window(h,side,near) for h in hits]
    valid = sorted([r for r in candidates if r],key=lambda r:-r['matches'])
    if not valid:
        return ('UNMAPPED','.',0,0,'.','.',0),None
    h = valid[0]
    alternate = [v for v in valid[1:] if v['matches'] >= .85*h['matches']
                 and (h['contig']!=v['contig'] or h['strand']!=v['strand']
                      or abs(h['projected']-v['projected'])>1000)]
    sense = '+' if row['strand']==source['strand'] else '-'
    a,b = int(source['start']), int(source['end'])
    displacement = h['projected']-(a if h['upstream'] else b)
    if not 30<=h['mq']<255 or alternate:
        status = 'AMBIGUOUS'
    elif (h['contig']!=source['contig'] or sense!=h['strand'] or abs(displacement)>1000
          or (h['last']>a if h['upstream'] else h['first']<b)):
        status = 'CONFLICT'
    else:
        status = 'MATCH'
    hit = f"{h['contig']}:{h['first']}-{h['last']}:{h['strand']}"
    fields = status,hit,h['matches'],h['columns'],h['mq'],displacement,len(alternate)
    return fields,(h['first'],h['last']) if status=='MATCH' else None


def near_conflicts(hits,side,row,source):
    """Audit other near-ties inside the 4 kb neighborhood of the strongest HSP."""
    if ret.anchor(hits,side,row,source)[0]!='MATCH':
        return []
    eligible = sorted([r for r in hits if int(r[10])>=200 and int(r[9])>=.60*int(r[10])],
                      key=lambda r:-int(r[9]))
    head = eligible[0]
    return [v for v in eligible[1:] if int(v[9])>=.85*int(head[9])
            and v[5]==head[5] and v[4]==head[4] and abs(int(v[7])-int(head[7]))<=ret.SIZE
            and ret.anchor([v],side,row,source)[0]=='CONFLICT']


def audit(paf,query,row,source):
    sides,parts,matched,nearby = {},{},[],[]
    for side in 'LR':
        hits = paf.get(query+'.'+side,[])
        sides[side] = ret.anchor(hits,side,row,source)
        nearby.extend(near_conflicts(hits,side,row,source))
        for name,near in [('far',False),('near',True)] if side=='L' else [('near',True),('far',False)]:
            parts[side+'_'+name],bounds = window(hits,side,near,row,source)
            if bounds:
                matched.append(bounds)
    if row['strand']!=source['strand']:
        matched.reverse()
    unordered = any(l[1]>r[0] for l,r in zip(matched,matched[1:]))
    conflict = any(v[0]=='CONFLICT' for v in sides.values())
    failed = (conflict or bool(nearby) or unordered or any(v[0]=='CONFLICT' for v in parts.values()))
    both = all(v[0]=='MATCH' for v in sides.values())
    result = 'CONFLICT' if conflict else 'MATCH' if both else 'UNRESOLVED'
    def chain(k):
        if failed:
            return 'CONFLICT'
        return 'MATCH' if both and len(matched)>=k else 'UNRESOLVED'
    return (result,chain(3),chain(4),len(matched),int(unordered),len(nearby)),sides,parts,nearby

"""Group local hits without using focal species or target topology."""
from family_scan import defaultdict,Counter,Path,sys,read,write,re,genomes
from itertools import combinations

HEAD='id assembly contig start end strand state paired matches left right central first last hsp near_score'.split()
SUMMARY='assembly species hsp max_query max_paired full paired_only half_only mixed_overlap'.split()


def decode(row):
    x={f:int(row[f]) for f in ('qstart','qend','start','end','matches','columns')}
    h=dict(row,**x)
    if not 0<=h['qstart']<h['qend']<=212 or h['strand'] not in '+-' or h['start']<0:
        raise ValueError('bad coordinates')
    match,paired=set(),set()
    q=h['qstart']
    length=target=0
    parts=re.findall(r'(\d+)([=XDI])',h['geometry'])
    if ''.join(n+o for n,o in parts)!=h['geometry']:raise ValueError('bad geometry')
    for n,op in parts:
        n=int(n)
        if op=='=':match.update(range(q,q+n))
        if op in '=X':paired.update(range(q,q+n))
        if op!='D':q+=n
        if op!='I':target+=n
        length+=n
    if (len(match)!=h['matches'] or length!=h['columns'] or q!=h['qend']
            or h['end']-h['start']!=target or not length or float(h['evalue'])>0.0101):
        raise ValueError('inconsistent geometry')
    return dict(h,match=match,paired=paired)


def proposal(parts,size=212):
    p=set().union(*(h['paired'] for h in parts))
    m=set().union(*(h['match'] for h in parts))
    left=len(p & set(range(66)))
    right=len(p & set(range(size-66,size)))
    central=len(m & set(range(66,size-66)))
    if not p:return None
    primary=parts[0]
    if len(parts)==1:
        if len(p)<.8*size or min(left,right)<40 or central<30 or 4*primary['matches']<3*primary['columns']:
            return None
    else:
        a,b=parts
        if (a['strand']!=b['strand'] or min(left,right)<40 or central<20 or len(p)<.65*size
            or any(10*h['matches']<7*h['columns'] or len(h['paired'])<40 for h in parts)):
            return None
        if a['qstart']>b['qstart']:a,b=b,a
        gap=b['start']-a['end'] if a['strand']=='+' else a['start']-b['end']
        if not -10<=gap<=300 or a['qend']>b['qstart']+10:return None
    return dict(assembly=primary['assembly'],contig=primary['contig'],start=min(h['start'] for h in parts),
                end=max(h['end'] for h in parts),strand=primary['strand'],state='FULL' if len(parts)==1 else 'PAIR',
                paired=len(p),matches=len(m),left=left,right=right,central=central,first=min(p),last=max(p)+1,
                hsp=','.join(str(h['id']) for h in parts),score=sum(float(h['score']) for h in parts))


def collect(raw,size=212):
    # All records of a contig. Count mixed-overlap pairs only as a diagnostic.
    mixed=0
    candidates=[]
    for r in raw:
        x=proposal([r],size)
        if x:candidates.append(x)
    for a,b in combinations(raw,2):
        if (a['strand']!=b['strand'] and min(a['end'],b['end'])-max(a['start'],b['start'])>=40
                and len(a['paired']|b['paired'])>=138):mixed+=1
        p=proposal([a,b],size)
        if p:candidates.append(p)
    selected=[]
    for a in sorted(candidates,key=lambda h:(h['state']!='FULL',-h['score'],h['start'],h['strand'])):
        competing=next((b for b in selected if max(a['start'],b['start'])<min(a['end'],b['end'])),None)
        if competing:
            competing['near_score']=max(competing['near_score'],a['score'])
        else:
            a['near_score']=0
            selected.append(a)
    return selected,mixed


def classify(src,out):
    controls=list(read(src/'controls.tsv'))
    if (len(controls)!=13 or len({r['heldout_sha256'] for r in controls})!=1
            or min(int(r['matched_heldout']) for r in controls)<.95*212):
        raise ValueError('unstable panel')
    groups=defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(read(src/'hsps.tsv.gz'),1):
        groups[r['assembly']][r['contig']].append(decode(dict(r,id=i)))
    rows,stats=[],[]
    for g in read(src/'assemblies.tsv'):
        name=g['assembly']
        data=groups.pop(name,{})
        raw=[r for records in data.values() for r in records]
        selected=[]
        mixed=0
        for c,h in data.items():
            loci,n=collect(h)
            selected.extend(loci)
            mixed+=n
        for r in sorted(selected,key=lambda x:(x['contig'],x['start'])):
            r['id']='F%04d'%(len(rows)+1)
            rows.append([r[k] for k in HEAD])
        stat=Counter(r['state'] for r in selected)
        only=sum(len(r['paired'])>=80 and not any(r['contig']==x['contig'] and
                max(r['start'],x['start'])<min(r['end'],x['end']) for x in selected) for r in raw)
        stats.append([name,g['species'],len(raw),max((r['qend']-r['qstart'] for r in raw),default=0),
                      max((len(r['paired']) for r in raw),default=0),stat['FULL'],stat['PAIR'],only,mixed])
    if groups:raise ValueError('unknown assembly')
    write(out/'candidates.tsv',HEAD,rows)
    write(out/'screen.tsv',SUMMARY,stats)
    print((out/'screen.tsv').read_text())


if __name__=='__main__':
    classify(*map(Path,sys.argv[1:]))

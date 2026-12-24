"""Annotation and fragment island screen. All coordinates are zero-based, half-open."""
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
import re
import sys

Y,E='droYak2','droEre1'
NEAR=['dm6','droSim1','droSec1']
VETO=re.compile(r'DNA[._ -]*REP[._ -]*1(?![0-9])|(?:^|[^A-Z0-9])D?INE[._ -]*1(?![0-9])|TART',re.I)
ANCHOR='id source contig a b mode label strand count veto'.split()
MAPPING='id contig left right strand gap l r l2 r2 nearL nearR farL farR'.split()

def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write(path,fields,rows):
    with path.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split() if isinstance(fields,str) else fields)
        w.writerows(rows)

def chain(rows,delta):
    group=[]
    end=-1
    for r in rows:
        if group and r[0]>end+delta:
            if len(group)>1:
                yield group
            group=[]
        group.append(r)
        end=max(r[1],end)
    if len(group)>1:
        yield group

def anchors(fly):
    n=0
    for species in (Y,E):
        bed=defaultdict(list)
        with (fly/(species+'.bed')).open() as f:
            for line in f:
                c,a,b,k,_,strand,family,cls=line.split()
                bed[c].append((int(a),int(b),family,strand))
        for c,rows in sorted(bed.items()):
            rows.sort()
            intervals={}
            clusters=defaultdict(list)
            for a,b,f,strand in rows:
                intervals[a,b]='single'
                clusters[re.sub(r'(_LTR|_I|-int)$','',f,re.I),strand].append((a,b,f,strand))
            for distance in (35,250):
                for group in chain(rows,distance):
                    intervals.setdefault((group[0][0],max(v[1] for v in group)),f'island{distance}')
            for parts in clusters.values():
                for group in chain(parts,3000):
                    intervals.setdefault((group[0][0],max(v[1] for v in group)),'interrupted')
            j=0
            for (a,b),mode in sorted(intervals.items()):
                if b-a<35 or b-a>50000 or a<120: continue
                while j<len(rows) and rows[j][1]<=a: j+=1
                labels=set()
                strand=set()
                count=0
                for i in range(j,len(rows)):
                    x,z,f,d=rows[i]
                    if x>=b:break
                    if z>a:
                        labels.add(f)
                        strand.add(d)
                        count+=1
                n+=1
                yield (f'A{n:06d}',species,c,a,b,mode,','.join(sorted(labels)),
                       ''.join(sorted(strand)),count,int(any(VETO.search(f) for f in labels)))

def prepare(fly,out):
    entries=list(anchors(fly))
    write(out/'anchors.tsv',ANCHOR,entries)
    with (out/'query.txt').open('w') as f:
        for k,s,c,a,b,*_ in entries: print(k,s+':'+c,a,b,file=f)
    print(Counter((r[1],r[5]) for r in entries))

def mappings(path):
    result={}
    with gzip.open(path,'rt') as f:
        for line in f:
            fields=line.split()
            if len(fields)!=len(MAPPING):raise ValueError(line)
            k,c,x,y,s,*vals=fields
            r=dict(zip(MAPPING,[k,c,int(x),int(y),s,*map(int,vals)]))
            if k in result or r['gap']!=(int(y)-int(x))*(1 if s=='+' else -1):
                raise ValueError(k)
            result[k]=r
    return result

def lengths(r):
    a,b=int(r['a']),int(r['b'])
    return a,b,b-a

def index(data):
    return {g:mappings(data/(g+'.gz')) for g in [Y,E,*NEAR]}

def nominated(entries,db):
    for r in entries:
        k,g=r['id'],r['source']
        a,b,n=lengths(r)
        own=db[g].get(k)
        other=E if g==Y else Y
        t=db[other].get(k)
        selfok=own and own['contig']==r['contig'] and own['left']==a and own['right']==b
        gap=[db[x][k]['gap'] if k in db[x] else None for x in NEAR]
        paired=t and t['gap']>=35 and abs(t['gap']-n)<=max(24,n*.30)
        liberal=sum(v is not None and abs(v)<=min(40,n*.55) for v in gap)
        close=sum(v is not None and abs(v)<=15 for v in gap)
        if not selfok: status='SELF'
        elif not paired: status='NO_PAIR'
        elif not liberal: status='NO_SHORT'
        elif r['veto']=='1': status='SOURCE_VETO'
        else: status='REMAP'
        yield r,status,t,gap,close,liberal

def stage(data,out):
    entries=read(data/('anchors.tsv.gz' if (data/'anchors.tsv.gz').exists() else 'anchors.tsv'))
    db=index(data)
    table=[]
    totals=Counter()
    for r,s,t,gaps,close,liberal in nominated(entries,db):
        totals[r['mode'],s]+=1
        if s not in ('REMAP','SOURCE_VETO'):
            continue
        table.append((*r.values(),s,t['contig'],*sorted((t['left'],t['right'])),t['strand'],
                      *(x if x is not None else '.' for x in gaps),close,liberal))
    write(out/'screen.tsv',ANCHOR+'status partner p0 p1 relative dm6 droSim1 droSec1 close liberal'.split(),table)
    write(out/'totals.tsv','mode status count',((*k,n) for k,n in sorted(totals.items())))
    print(Counter((r[10],r[-2]) for r in table))
    print(Counter((r[10],r[-1]) for r in table))

if __name__=='__main__':
    actions={'stage':stage, 'prepare':prepare}
    if len(sys.argv)!=4 or sys.argv[1] not in actions:
        raise SystemExit("expected one of "+", ".join(actions)+" and two paths")
    actions[sys.argv[1]](*map(Path,sys.argv[2:]))

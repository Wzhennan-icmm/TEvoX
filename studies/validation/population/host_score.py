"""Compare disjoint proximal and distal anchors, whole flanks and exact junctions."""
from collections import defaultdict
from pathlib import Path
import sys

from host_live import GCF,WIDTH,SEGMENTS,IDS,TARGET,read,write
from orth_project import contiguous
from testsites_score import count,project,near


def load(path):
    alignments=defaultdict(list)
    for r in read(path):
        m=project(r)
        if len(m)*10>=int(r['length'])*7 and int(r['matches'])*4>=int(r['span'])*3:
            alignments[r['assembly'],r['query']].append((r['contig'],r['strand'],m,int(r['mapq'])))
    return alignments


def unique(records):
    return records[0] if len(records)==1 and records[0][3]>=30 else None


def joint(maps,asm,k,n):
    candidates=[]
    for mode in ('J','N'):
        h=unique(maps[asm,k+mode])
        if h is None:continue
        c,z,d,q=h
        end=WIDTH+(n if mode=='N' else 0)
        a,b=contiguous(d,WIDTH),contiguous(d,end)
        if a is None or b is None:continue
        if min(count(d,WIDTH-48,WIDTH),count(d,end,end+48))<30:continue
        matches=count(d,WIDTH+1,end-1)
        if mode=='N' and (matches*5<(n-2)*4 or abs(b-a-n)>10):continue
        if b<a:continue
        word=int(all(count(d,j-1,j+1)==2 for j in [WIDTH,end]))
        candidates.append((c,z,a,b,'SHORT' if mode=='J' else 'LONG',word,matches))
    if len(candidates)==1:return candidates[0]
    u=unique(maps[asm,k+'LW'])
    v=unique(maps[asm,k+'RW'])
    if u is None or v is None or u[:2]!=v[:2]:return None
    a,b=near(u[2],WIDTH,True),near(v[2],0,False)
    if a is None or b is None or not a<=b<=a+10000:return None
    return (*u[:2],a,b,'CONFLICT' if candidates else 'GEOMETRY','.','.')


def anchor(maps,asm,k,side,tag,c,z,cut):
    records=maps[asm,k+side+tag]
    h=unique(records)
    if h is None:return (len(records),'.','.',0)
    contig,strand,d,mq=h
    if (c,z)!=(contig,strand):return (len(records),'.','.',0)
    lo,hi=SEGMENTS[tag]
    if tag=='W':
        point=near(d,WIDTH if side=='L' else 0,side=='L')
        if point is None:return (len(records),'.','.',0)
        delta=point-cut
        i=WIDTH-12 if side=='L' else 0
        j=cut-12 if side=='L' else cut
        exact=int(all(i+p in d and d[i+p][0]==p+j for p in range(12)))
        return (len(records),delta,exact,int(abs(delta)<=8))
    mid=sorted(d)[len(d)//2]
    delta=d[mid][0]-mid-(-hi if side=='L' else lo)-cut
    return (len(records),delta,'.',int(abs(delta)<=max(100,hi//10)))


def examine(maps,asm,k,c,z,a,b):
    report=[]
    tiles=[]
    for side,cut in [('L',a),('R',b)]:
        checks={tag:anchor(maps,asm,k,side,tag,c,z,cut) for tag in SEGMENTS}
        for tag,(hits,delta,exact,good) in checks.items():
            report.append([side,tag,hits,delta,exact,good])
        w=checks['W']
        tiles.append((w[3],int(w[2]==1),checks['A'][3],checks['B'][3]+checks['C'][3]))
    return ([sum(x) for x in list(zip(*tiles))[:3]]+[min(g[3] for g in tiles)],report)


def forward(src,out):
    n={r['id']:int(r['right'])-int(r['left']) for r in read(src/'sites.tsv')}
    rows=[]
    anchors=[]
    maps=load(src/'maps.tsv.gz')
    for asm in TARGET:
        for k in IDS:
            candidate=joint(maps,asm,k,n[k])
            if candidate is None:
                rows.append([asm,k,'.','.','.','.','UNRESOLVED','.','.',0,0,0,0])
                continue
            c,z,a,b,state,word,matches=candidate
            checks,report=examine(maps,asm,k,c,z,a,b)
            x,y=(a,b) if z=='+' else (-b,-a)
            rows.append([asm,k,c,z,x,y,state,word,matches,*checks])
            anchors.extend([[asm,k,*r] for r in report])
    write(out/'junctions.tsv',('assembly id contig strand start end state same_word body_match '
          'full_arms exact_arms near_anchors min_distal').split(),rows)
    write(out/'anchors.tsv','assembly id side tile competing delta exact coherent'.split(),anchors)


def both_precise(r):
    return int(r['exact_arms'])==2 and int(r['min_distal'])>=1


def reverse(src,out):
    maps=load(src/'reverse.tsv.gz')
    sites={r['id']:r for r in read(src/'sites.tsv')}
    windows={(r['assembly'],r['id']):r for r in read(src/'windows.tsv')}
    reports=[]
    rows=[]
    for r in read(out/'junctions.tsv'):
        k=r['id']
        t=r['assembly']
        win=windows.get((t,k))
        s=sites[k]
        checks,report=examine(maps,GCF,t+'_'+k,s['contig'],'+',int(s['left']),int(s['right']))
        reports.extend([[t,k,*q] for q in report])
        if r['state'] not in {'LONG','SHORT'}:
            status=r['state']
        elif not win or int(win['center_N'])!=0:
            status='GAP'
        elif r['same_word']!='1':
            status='WORD_CHANGED'
        elif not both_precise(r) or checks[1]!=2 or checks[-1]<1:
            status='ARM_WARNING'
        elif int(r['near_anchors'])!=2 or checks[2]!=2:
            status='DISTAL_RESCUE'
        else:status='CONCORDANT'
        rows.append([t,k,r['contig'],r['start'],r['end'],r['state'],r['same_word'],
                     r['exact_arms'],r['near_anchors'],r['min_distal'],*checks,status])
    write(out/'returns.tsv','assembly id side tile competing delta exact coherent'.split(),reports)
    write(out/'audit.tsv',('assembly id contig start end junction same_word exact near min_distal '
          'return_full return_exact return_near return_min_distal result').split(),rows)


if __name__=='__main__':
    {'forward':forward,'reverse':reverse}[sys.argv[1]](*map(Path,sys.argv[2:]))

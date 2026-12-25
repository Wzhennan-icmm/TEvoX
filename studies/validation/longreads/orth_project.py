"""Re-score single-path body coverage and independent arm placement."""
from collections import defaultdict
from pathlib import Path
import sys
from orth_map import read,write,W,TARGETS,PRIMARY
from testsites_score import project, near, count

COLUMNS=('locus_id assembly contig strand start end allele same_pair left48 right48 '
         'body_matches raw_arm_hits proximal_arms').split()


def qualified(file):
    records=defaultdict(list)
    for r in read(file):
        if int(r['mapq'])<30 or int(r['matches'])*4<3*int(r['span']):continue
        d=project(r)
        if len(d)>=500:records[r['query']].append((r['contig'],r['strand'],d))
    return {k:obs[0] for k,obs in records.items() if len(obs)==1}


def contiguous(d,cut):
    if cut not in d:return None
    x=d[cut][0]
    if all(i in d and d[i][0]==x+i-cut for i in range(cut-12,cut+12)):
        return x


def check(k,t,h,n):
    calls=[]
    for allele,q in [('LONG',W+n),('SHORT',W)]:
        hit=h.get(k+('N' if allele=='LONG' else 'J'))
        if not hit:continue
        c,z,d=hit
        a,b=contiguous(d,W),contiguous(d,q)
        left,right=count(d,W-48,W),count(d,q,q+48)
        matches=count(d,W+1,q-1)
        if a is None or b is None or min(left,right)<30:continue
        if q>W and (5*matches<4*(n-2) or abs(b-a-n)>10):continue
        word=all(count(d,i-1,i+1)==2 for i in (W,q))
        arms=0
        proximal=0
        for side,x in [('L',a),('R',b)]:
            origin=h.get(k+side)
            if not origin or origin[:2]!=(c,z):continue
            w=origin[2]
            p=W if side=='L' else 0
            distal=w[max(w) if side=='L' else min(w)][0]
            if (side=='L' and distal>x+8) or (side=='R' and distal<x-8):continue
            arms+=1
            exact=near(w,p,side=='L')
            if exact is not None and abs(x-exact)<=8:proximal+=1
        lo,hi=(a,b) if z=='+' else (-b,-a)
        calls.append([k,t,c,z,lo,hi,allele,int(word),left,right,matches,arms,proximal])
    return calls[0] if len(calls)==1 else [k,t,'.','.','.','.',
                'CONFLICT' if len(calls)>1 else 'NO_SPAN',0,0,0,0,0,0]


def locate(src,out,partial=False):
    data=[]
    sites=list(read(src/'sites.tsv'))
    for t in TARGETS:
        file=src/(t+'.tsv.gz')
        if partial and not file.exists():continue
        h=qualified(file)
        for r in sites:
            data.append(check(r['locus_id'],t,h,int(r['second'])-int(r['first'])))
    write(out/'coordinates.tsv',COLUMNS,data)


if __name__=='__main__':
    locate(Path(sys.argv[1]),Path(sys.argv[2]),len(sys.argv)>3)

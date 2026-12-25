"""Exhaustive label tests of reference mismatch patterns outside the event."""
from itertools import combinations
from pathlib import Path
import re
import sys
from collections import Counter
from links import tr,mx,key

COLUMNS='id interval side omitted n_long n_short columns score permutations_ge permutations p holm_two'.split()


def calls(r,a,b):
    result={}
    t=int(r['tstart'])
    for n,op in re.findall(r'(\d+)([=XDI])',r['cigar']):
        n=int(n)
        if op in '=X':
            for j in range(max(a-4000,t),min(t+n,b+4000)):
                if j<a-30:result[j-a]=int(op=='X')
                if j>=b+30:result[j-b+1]=int(op=='X')
        if op!='I':t+=n
    return result


def test(matrix,labels,width,side):
    n=len(labels)
    short=[i for i,x in enumerate(labels) if x=='SHORT']
    m=len(short)
    if not 0<m<n:raise ValueError('need both labels')
    features=Counter()
    for col in set().union(*matrix):
        if abs(col)>width or (side=='R' and col<0) or (side=='L' and col>0):continue
        vals=tuple(row.get(col,-1) for row in matrix)
        if (vals.count(-1)*5>n or vals.count(-1)>=min(m,n-m)
                or min(vals.count(0),vals.count(1))<2):continue
        features[vals]+=1
    size=sum(features.values())
    if not size:return [0,'.',0,0,1.0]
    patterns=[(f,f.count(1),n-f.count(-1),w) for f,w in features.items()]
    def statistic(subset):
        total=0.
        for f,errors,count,w in patterns:
            v=[f[i] for i in subset]
            mask=m-v.count(-1)
            x=v.count(1)
            total+=w*(x/mask-(errors-x)/(count-mask))**2
        return total/size
    observed=statistic(short)
    more=total=0
    for subset in combinations(range(n),m):
        more+=statistic(subset)>=observed-1e-12
        total+=1
    return [size,format(observed,'.9f'),more,total,more/total]


def run(src,out):
    raw={key(r):r for r in tr.table(src/'map.tsv.gz',tr.ALIGN) if r['primary']=='P'}
    sites=mx.intervals(src/'targets.tsv')
    observations=list(tr.table(out/'main/observations.tsv',mx.OBS))
    results=[]
    primary=[]
    for k in ['F0023','F0024']:
        c,a,b=sites[k]
        group=[r for r in observations if r['id']==k and r['decision']=='KEEP']
        data=[(r['query'],r['evidence'],calls(raw[key(r)],a,b)) for r in group]
        assert all(raw[key(r)]['contig']==c for r in group)
        def one(width=2000,side='both',omit='.'):
            selected=[r for r in data if r[0]!=omit]
            labels=[r[1] for r in selected]
            matrix=[r[2] for r in selected]
            res=test(matrix,labels,width,side)
            row=[k,width,side,omit,labels.count('LONG'),labels.count('SHORT'),*res,'.']
            results.append(row)
            return row
        primary.append(one())
        one(1000)
        one(4000)
        for arm in 'LR':one(side=arm)
        for q,_,_ in data:one(omit=q)
    first,second=sorted(primary,key=lambda x:x[-2])
    first[-1]=min(1.,first[-2]*2)
    second[-1]=max(first[-1],second[-2])
    tr.write(out/'association.tsv',COLUMNS,results)


if __name__=='__main__':run(*map(Path,sys.argv[1:]))

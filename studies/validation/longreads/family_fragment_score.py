"""Test whether a one-ended or reverse-overlapping hit can nominate a shared locus."""
from family_halves import targets,read,write,sys,Path,GCF,defaultdict,LEN,META
from testsites_score import project,count,near

HEAD='id target left right full contig start end strand full_matches full_span exact_arm_overlap status'.split()


def score(src,out):
    meta=list(read(src/'fragments.tsv'))
    expected=targets(src)
    if [[r[k] for k in META[:9]] for r in meta]!=[[str(x) for x in row] for row in expected]:
        raise ValueError('wrong fragment panel')
    jobs=defaultdict(list)
    for r in read(src/'fragment_hits.tsv.gz'):
        if int(r['mapq'])>=30 and int(r['matches'])*4>=3*int(r['span']):
            hit=project(r)
            if len(hit)>=500:jobs[r['query'][:-1],r['target'],r['query'][-1]].append((r,hit))
    loci=list(read(out/'candidates.tsv'))
    result=[]
    for row in meta:
        k=row['id']
        n=int(row['end'])-int(row['start'])
        for target in [GCF['erecta'],GCF['yakuba'],'orena','santomea','teissieri','dm6']:
            l,r,f=[jobs[k,target,tag] for tag in 'LRN']
            dst=[k,target,len(l),len(r),len(f),'.','.','.','.',0,'.','.']
            call='NO_UNIQUE_ARMS'
            if len(l)==len(r)==1:
                (a,x),(b,y)=l[0],r[0]
                call='DISCORDANT'
                if (a['contig'],a['strand'])==(b['contig'],b['strand']):
                    u,v=x[max(x)][0]+1,y[min(y)][0]
                    start,end=(u,v) if a['strand']=='+' else (-v,-u)
                    dst[5:9]=[a['contig'],start,end,a['strand']]
                    if start<end:
                        call='DISTAL_ONLY'
                        candidates=[h['id'] for h in loci if h['assembly']==target and
                                    h['contig']==a['contig'] and int(h['start'])<end and int(h['end'])>start]
                        dst[11]=','.join(candidates) or '.'
                        if len(f)==1:
                            parent,h=f[0]
                            if (parent['contig'],parent['strand'])==(a['contig'],a['strand']):
                                dst[9]=count(h,LEN,LEN+n)
                                p,q=near(h,LEN,True),near(h,LEN+n,False)
                                if p is not None and q is not None:
                                    dst[10]=q-p
                                    left,right=near(x,LEN,True),near(y,0,False)
                                    if (left is not None and right is not None and abs(left-p)<=8
                                        and abs(right-q)<=8 and abs(q-p-n)<=8 and dst[9]>=.8*n):
                                        call='FRAGMENT_ONLY'
            result.append([*dst,call])
    write(out/'fragment_review.tsv',HEAD,result)
    print('Erecta GCF projections')
    for row in result:
        if row[0]=='H02':print(*row)


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

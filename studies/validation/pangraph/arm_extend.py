"""Independent end-to-end return in the neighborhood of a clipped arm hit."""
from collections import defaultdict
from pathlib import Path
import sys
from return_check import panel, eligible, reference, genome, rc, read, write, project, SHELL

N=600
FIELDS='locus_id sample arm contig base projection endpoint_ties score margin matches columns last48 last12'.split()


def extend(q,s):
    """Free target ends only. Trace every terminal base, including mismatches."""
    if not q or not s:raise ValueError('empty alignment')
    m=len(s)
    old=[0]*(m+1)
    directions=[None]
    for i,b in enumerate(q,1):
        line=[-4*i]+[0]*m
        step=bytearray(m+1)
        for j,x in enumerate(s,1):
            v=old[j-1]+(2 if b==x and b in 'ACGT' else -3)
            if old[j]-4>v:
                v=old[j]-4
                step[j]=1
            if line[j-1]-4>v:
                v=line[j-1]-4
                step[j]=2
            line[j]=v
        directions.append(step)
        old=line
    score=max(old)
    end=old.index(score)
    margin=score-max(v for j,v in enumerate(old) if abs(j-end)>8)
    i,j=len(q),end
    cols=matches=proximal=aligned=0
    while i>0:
        cols+=1
        op=directions[i][j] if j else 1
        if op==0:
            if q[i-1]==s[j-1] and q[i-1] in 'ACGT':
                matches+=1
                proximal+=i>len(q)-48
            if i>len(q)-12 and j-end==i-len(q):aligned+=1
        if op!=2:i-=1
        if op!=1:j-=1
    return end,old.count(score),score,margin,matches,cols,proximal,aligned


def measure(b,root,d):
    loci=eligible(panel(root,'cross')/'target_pair')
    queries={}
    jobs=defaultdict(lambda:defaultdict(list))
    for (k,t),r in loci.items():jobs[t][r['contig']].append((k,int(r['cut']),r['strand']))
    for t,j in jobs.items():
        for c,seq,(k,p,z) in genome(reference(b,t),j):
            text=seq[p-N:p+N].decode()
            if z=='-':text=rc(text)
            queries[k,t,'L']=text[:N]
            queries[k,t,'R']=text[N:][::-1]
    hits=defaultdict(list)
    for r in read(d/'alignments.tsv.gz'):
        if r['target']!='yakuba' or int(r['mapq'])<30 or int(r['matches'])*4<3*int(r['span']):continue
        x=project(r)
        if len(x)>=500:hits[tuple(r['query'].split('.'))].append((r,x))
    tasks=defaultdict(list)
    for key,records in hits.items():
        if len(records)!=1:continue
        (r,x),=records
        if r['strand']!='+':continue
        i=max(x) if key[2]=='L' else min(x)
        approx=x[i][0]+(SHELL if key[2]=='L' else 0)-i
        tasks[r['contig']].append((key,approx))
    rows=[]
    for c,seq,(key,base) in genome(reference(b,'yakuba'),tasks):
        left=key[2]=='L'
        lo,hi=(base-2*N,base+N) if left else (base-N,base+2*N)
        if lo<0 or hi>len(seq):continue
        s=seq[lo:hi].decode()
        end,*stats=extend(queries[key],s if left else s[::-1])
        rows.append([*key,c,base,lo+end if left else hi-end,*stats])
    write(d/'extensions.tsv',FIELDS,sorted(rows))


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))

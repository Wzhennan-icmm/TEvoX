"""Project independent Pao homologs and audit common flanking repeats."""
from tempfile import TemporaryDirectory
from pao_live import (Path,sys,read,write,sha256,defaultdict,fasta_records,project,
                      classify,genomes,rc,FOCAL)
from family_context import hsp,ALIGN

N=7184


def states(r,s):
    mapping=project(r)
    full=r['query']=='full'
    cut=classify(r)[-3]
    lo,hi=cut-12,cut+12
    if full:
        if r['strand']=='+':hi+=214
        else:lo-=214
    if not (0<=lo<hi<=len(s)) or set(s[lo:hi])-set(b'ACGT'):
        raise ValueError('unresolved central bases')
    row={}
    for i in range(N):
        j=i if i<674 else i+(216 if full else 2)
        if j not in mapping:continue
        p=mapping[j][0]
        x=chr(s[p]) if p>=0 else rc(chr(s[-p-1]))
        if x in 'ACGT':row[i]=x
    return row,sha256(s[lo:hi]).hexdigest()


def symbols(keys,observed):
    for j in range(N):
        index={}
        vector=[]
        for k in keys:
            x=observed[k].get(j)
            vector.append('.' if not x else str(index.setdefault(x,len(index))))
        yield [j,*vector]


def measure(b,d):
    lib=b/'a20/clean/library.fa'
    paths={t:path for t,_,path in genomes(b)}
    lookup={}
    for r in read(d/'origins.tsv'):
        lookup[r['target'],r['contig'],r['a'],r['b'],r['strand']]=r['id']
    contexts=defaultdict(lambda:defaultdict(list))
    for r in read(d/'centers.tsv.gz'):
        if r['target'] not in FOCAL:continue
        verdict=classify(r)
        if verdict and verdict[-1]!='UNRESOLVED':
            k=lookup[r['target'],r['contig'],r['tstart'],r['tend'],r['strand']]
            contexts[r['target']][r['contig']].append((k,r))
    matrix={}
    summary=[]
    flanks={}
    for t,by in contexts.items():
        for c,s in fasta_records(paths[t]):
            for k,r in by.pop(c,[]):
                state,digest=states(r,s)
                if k in matrix:raise ValueError('duplicate Pao position')
                matrix[k]=state
                a,u=int(r['tstart']),int(r['tend'])
                summary.append([k,len(state),digest])
                flanks[k+'L']=s[a-5000:a].decode()
                flanks[k+'R']=s[u:u+5000].decode()
            if not by:break
        if by:raise ValueError('missing Pao position')
    if set(matrix)!=set(lookup.values()):raise ValueError('incomplete copy list')
    keys=sorted(matrix)
    write(d/'symbols.tsv.gz',['column',*keys],symbols(keys,matrix))
    write(d/'observed.tsv','id informative center_sha256'.split(),sorted(summary))
    with TemporaryDirectory(dir=d) as tmp:
        q=Path(tmp)/'hosts.fa'
        with q.open('w') as f:
            for k,x in sorted(flanks.items()):
                if len(x)!=5000:raise ValueError('short host')
                print('>'+k,x,sep='\n',file=f)
        for name,subject in [('outside',q),('library',lib)]:
            data=(r for r in hsp(q,subject,'1e-8','11')
                  if int(r[7])>=75 and int(r[6])*4>=3*int(r[7]) and
                  (name=='library' or r[0][:-1]!=r[1][:-1]))
            write(d/(name+'.tsv.gz'),ALIGN,data)
    write(d/'library.tsv',['file','sha256'],[[str(lib.relative_to(b)),sha256(lib.read_bytes()).hexdigest()]])


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))

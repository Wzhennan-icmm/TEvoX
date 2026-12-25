"""Check long and short GCF homologs on the same coordinates outside the 214 bp event."""
from nest_measure import read,write,GCF,genomes,Path,sys,fasta_records,project,classify,defaultdict
from family_scan import rc
from itertools import combinations


def live(b,d):
    path=next(p for g,sp,p in genomes(b) if g==GCF['yakuba'])
    refs=list(read(d/'sources.tsv'))
    names={(r['contig'],int(r['end'])):r['query'][:-1] for r in refs if r['query'].endswith('L')}
    hits=defaultdict(list)
    for r in read(d/'maps.tsv.gz'):
        if r['target']!=GCF['yakuba'] or r['query'] not in ('full','short'):continue
        if classify(r)[-1]=='UNRESOLVED':continue
        name=names[r['contig'],int(r['tstart'])]
        hits[r['contig']].append((name,r))
    projected={}
    for c,seq in fasta_records(path):
        for name,r in hits.pop(c,[]):
            p=project(r)
            # Omit both target words and the interval between them.
            letters={}
            for i in range(7184):
                q=i if i<674 else i+(216 if r['query']=='full' else 2)
                if q not in p:continue
                x=p[q][0]
                ch=chr(seq[x]) if x>=0 else rc(chr(seq[-x-1]))
                if ch in 'ACGT':letters[i]=ch
            projected[name]=letters
    if set(projected)!=set(names.values()):raise ValueError('unobserved Pao match')
    rows=[]
    for k,j in combinations(sorted(projected),2):
        x,y=projected[k],projected[j]
        pair=[k,j]
        for lo,hi in [(0,674),(674,1674),(0,7184)]:
            shared=[i for i in x.keys() & y.keys() if lo<=i<hi]
            pair.extend([len(shared),sum(x[i]==y[i] for i in shared)])
        rows.append(pair)
    write(d/'pair_columns.tsv','first second left paired_left right paired_right all paired_all'.split(),rows)


def score(src,out):
    result=[]
    data=list(read(src/'pair_columns.tsv'))
    names={r['query'][:-1] for r in read(src/'sources.tsv')}
    if sorted((r['first'],r['second']) for r in data)!=list(combinations(sorted(names),2)):
        raise ValueError('missing comparisons')
    for r in data:
        v=[r['first'],r['second']]
        for k in ('left','right','all'):
            n,m=int(r[k]),int(r['paired_'+k])
            if not 0<m<=n:raise ValueError('invalid count')
            v.extend([n,'%.3f'%(100*m/n)])
        result.append(v)
    write(out/'homology.tsv','first second n_left identity_left n_right identity_right n_all identity_all'.split(),result)
    for row in result:
        if row[0]=='F0014':print(*row)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

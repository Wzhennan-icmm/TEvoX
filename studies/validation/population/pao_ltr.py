"""Measure the outer LTR boundaries without using the nested short core."""
from pao_live import sys,Path,read,write,fasta_records,genomes,rc,defaultdict,sha256,classify,Y
from tempfile import TemporaryDirectory
from family_context import hsp,ALIGN
from collections import Counter
from statistics import median


def length(s,a,b):
    return max((n for n in range(1,13) if a>=n and b+n<=len(s) and
                not set(s[a-n:a]+s[b:b+n])-set('ACGT') and s[a-n:a]==s[b:b+n]),default=0)


def distance(x,y):
    # Unit cost substitutions and gaps.
    prev=list(range(len(y)+1))
    for a,c in enumerate(x,1):
        now=[a]
        for j,d in enumerate(y,1):
            now.append(min(prev[j-1]+(c!=d),prev[j]+1,now[-1]+1))
        prev=now
    return prev[-1]


def ends(rows):
    spans=defaultdict(dict)
    for r in rows:
        if not r['subject'].endswith('_LTR#LTR/Pao'):continue
        if int(r['length'])<200 or 5*int(r['matches'])<4*int(r['length']):continue
        a,b=int(r['qstart']),int(r['qend'])
        side=r['query'][-1]
        if (side=='L' and b!=5000) or (side=='R' and a!=1):continue
        u,v=int(r['sstart']),int(r['send'])
        if min(u,v)==1:spans[r['subject'],u,v][side]=b-a+1
    support=Counter((k['L'],k['R']) for k in spans.values() if len(k)==2)
    if not support:return 0,0,0
    (a,b),n=support.most_common(1)[0]
    if list(support.values()).count(n)>1:return 0,0,0
    return a,b,n


def measure(b,d):
    paths={t:p for t,_,p in genomes(b)}
    prior=b/'a22/TEvoX-validation/family'
    holdout={r['id'] for r in read(prior/'holdout.tsv') if r['species']=='yakuba'}
    sites=defaultdict(list)
    for r in read(prior/'review.tsv'):
        if r['id'] in holdout|{'F0014'}:sites[r['contig']].append(r)
    full={}
    for r in read(d/'centers.tsv.gz'):
        if r['query']!='full':continue
        call=classify(r)
        if call and call[-1]=='LONG_LIKE':
            if r['target'] in full:raise ValueError('new carrier, revise sampling')
            full[r['target']]=r
    if Y not in full:raise ValueError('unresolved F0014')
    core={}
    for t,r in sorted(full.items()):
        for c,s in fasta_records(paths[t]):
            if t==Y:
                for row in sites.pop(c,[]):
                    x=s[int(row['start']):int(row['end'])].decode()
                    core[row['id']]=x if row['strand']=='+' else rc(x)
            if c==r['contig']:r['seq']=s.decode()
            if 'seq' in r and (t!=Y or not sites):break
    if sites or set(core)!=holdout|{'F0014'}:raise ValueError('missing core')
    with TemporaryDirectory(dir=d) as temp:
        q=Path(temp)/'outer.fa'
        with q.open('w') as f:
            for t,r in sorted(full.items()):
                a,u,s=int(r['tstart']),int(r['tend']),r['seq']
                if a<5000 or u+5000>len(s):raise ValueError('missing flank')
                print('>'+t+'L',s[a-5000:a],'>'+t+'R',s[u:u+5000],sep='\n',file=f)
        hsps=[r for r in hsp(q,b/'a20/clean/library.fa','1e-8','11')
              if r[1].endswith('_LTR#LTR/Pao') and int(r[7])>=100]
    write(d/'ltr_hits.tsv.gz',ALIGN,hsps)
    observed=[]
    shifted=[]
    for t,r in sorted(full.items()):
        x,y,n=ends([dict(zip(ALIGN,h)) for h in hsps if h[0][:-1]==t])
        if not n:raise ValueError('inconsistent LTR endpoints')
        a,u,s=int(r['tstart']),int(r['tend']),r['seq']
        start,end=a-x,u+y
        left,right=s[start:a],s[u:end]
        cut=classify(r)[-3]
        i,j=(cut,cut+212) if r['strand']=='+' else (cut-212,cut)
        if (s[i:j] if r['strand']=='+' else rc(s[i:j]))!=core['F0014']:
            raise ValueError('wrong element')
        if set(s[start-12:end+12])-set('ACGT'):raise ValueError('assembly gap')
        motif=lambda z:int(z.startswith('TG') and z.endswith('CA'))
        observed.append([t,r['contig'],a,u,i,j,x,y,n,distance(left,right),motif(left),motif(right),
             length(s,start,end),length(s,i,j),sha256(s[start-5:end+5].encode()).hexdigest()])
        for tag,p,q in [('outer',start,end),('inner',i,j)]:
            counts=Counter(length(s,p+h,q+h) for h in range(-1000,1001) if h and
                           not set(s[p+h-12:p+h]+s[q+h:q+h+12])-set('ACGT'))
            for k,count in sorted(counts.items()):shifted.append([t,tag,k,count])
    write(d/'ltr_observed.tsv',('target contig start end core_start core_end L R supporting_labels '
          'distance canonicalL canonicalR outer_repeat inner_repeat interval_sha256').split(),observed)
    write(d/'shifted.tsv','target site longest_repeat n'.split(),shifted)
    rows=[(k,len(seq),distance(core['F0014'],seq)) for k,seq in sorted(core.items()) if k!='F0014']
    write(d/'repeat_distance.tsv','id length edits'.split(),rows)


def score(src,out):
    rows=[]
    distances=list(read(src/'repeat_distance.tsv'))
    if not distances:raise ValueError('missing comparisons')
    edits=[int(r['edits'])/max(212,int(r['length'])) for r in distances]
    for r in read(src/'ltr_observed.tsv'):
        t=r['target']
        x,y,n=ends(h for h in read(src/'ltr_hits.tsv.gz') if h['query'][:-1]==t)
        if [x,y,n]!=[int(r[c]) for c in ('L','R','supporting_labels')] or not n:
            raise ValueError('LTR endpoint discrepancy')
        a,b=int(r['start'])-x,int(r['end'])+y
        i,j=int(r['core_start']),int(r['core_end'])
        if not a+x<i<j<b-y or j-i!=212:raise ValueError('inconsistent nesting')
        d=int(r['distance'])/max(x,y)
        row=[t,r['contig'],a,b,x,y,r['canonicalL'],r['canonicalR'],r['distance'],f'{100*d:.3f}',
             i,j,len(edits),f'{100*median(edits):.3f}',sum(e<d for e in edits)]
        for tag in ('outer','inner'):
            obs=int(r[tag+'_repeat'])
            groups=[h for h in read(src/'shifted.tsv') if h['target']==t and h['site']==tag]
            row.extend([obs,sum(int(h['n']) for h in groups if int(h['longest_repeat'])>=obs),
                        sum(int(h['n']) for h in groups)])
        rows.append(row)
    write(out/'nested.tsv',('target contig outer_start outer_end LTR_L LTR_R canonical_L canonical_R '
          'LTR_edits LTR_edits_pct core_start core_end comparisons median_core_edits_pct '
          'closer_cores outer_repeat outer_shift_ge outer_shifts inner_repeat inner_shift_ge inner_shifts').split(),rows)
    print((out/'nested.tsv').read_text())


if __name__=='__main__':
    {'live':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

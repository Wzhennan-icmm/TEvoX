"""Conservative background review, separate long-element embeddings and duplicates."""
from family_scan import Path,sys,read,write,Counter,defaultdict,GCF
from family_context import PAO,reduce

HEAD=('id assembly contig start end strand old length species tsd tir10 unique_left unique_right '
      'pao_left pao_right wing_left wing_right wing_veto exon transcript annotation_coverage veto '
      'component dual_wings status').split()


def unique(src,loci):
    good=Counter()
    competing=Counter()
    for r in read(src/'unique.tsv.gz'):
        name=r['query']
        k,side=name[:-1],name[-1]
        item=loci[k]
        start,end=int(item['start']),int(item['end'])
        left=(side=='L')==(item['strand']=='+')
        a,b=(start-1000,start) if left else (end,end+1000)
        if r['assembly']!=item['assembly']:raise ValueError('anchor assembly mismatch')
        if (r['contig']==item['contig'] and r['strand']==item['strand']
            and int(r['start'])==a and int(r['end'])==b):
            if int(r['mapq'])>=30 and int(r['matches'])==1000:good[name]+=1
        elif int(r['span'])>=800 and int(r['matches'])*5>=4*int(r['span']):
            competing[name]+=1
    return {k for k,n in good.items() if n==1 and not competing[k]}


def close(r):
    return 1000-int(r['qend']) if r['query'][-1]=='L' else int(r['qstart'])-1


def edges(src,loci):
    adjacent=defaultdict(dict)
    for r in read(src/'relatives.tsv.gz'):
        u,v=r['query'],r['subject']
        i,j=map(int,(r['sstart'],r['send']))
        reverse=i>j
        if reverse!=(u[-1]!=v[-1]) or int(r['length'])<90 or int(r['matches'])*4<3*int(r['length']):
            continue
        gap=1000-max(i,j) if v[-1]=='L' else min(i,j)-1
        if max(gap,close(r))>20:continue
        k=(u[:-1],v[:-1],reverse)
        adjacent[k][u[-1]]=max(int(r['length']),adjacent[k].get(u[-1],0))
    merged={k:k for k in loci}
    def find(x):
        while merged[x]!=x:
            merged[x]=merged[merged[x]]
            x=merged[x]
        return x
    def union(x,y):
        a,b=find(x),find(y)
        merged[max(a,b)]=min(a,b)
    rows=[]
    for (k,j,z),arms in sorted(adjacent.items()):
        if len(arms)==2:
            union(k,j)
            rows.append([k,j,'INVERTED' if z else 'DIRECT',arms['L'],arms['R']])
    by=defaultdict(list)
    for k,r in loci.items():
        by[r['assembly'],r['contig']].append((int(r['start']),int(r['end']),k))
    for spans in by.values():
        ordered=sorted(spans)
        for (_,end,k),(start,_,j) in zip(ordered,ordered[1:]):
            if start-end<=50000:
                union(k,j)
                rows.append([k,j,'NEAR',0,0])
    return {k:find(k) for k in merged},rows


def score(src,d):
    loci={r['id']:r for r in read(d/'candidates.tsv')}
    species={r['assembly']:r['species'] for r in read(src/'assemblies.tsv')}
    bd={r['id']:r for r in read(src/'boundaries.tsv')}
    if bd.keys()!=loci.keys():raise ValueError('missing boundaries')
    reduce(src,d,len(loci))
    tx={r['locus_id']:int(r['host']) for r in read(d/'seed_hosts.tsv.gz')}
    if tx.keys()!=loci.keys():raise ValueError('wrong transcript list')
    good=unique(src,loci)
    components,pairs=edges(src,loci)
    write(d/'links.tsv','first second orientation left right'.split(),pairs)
    dual=Counter(k for a,b,z,l,r in pairs if z!='NEAR' for k in (a,b))
    pao,flanks,denied,bodies=Counter(),Counter(),set(),set()
    veto={r['query'] for r in read(src/'references.tsv.gz') if r['veto']=='1'}
    for r in read(src/'pao.tsv.gz'):
        if (r['subject']==PAO and int(r['length'])>=90 and close(r)<=20 and
            int(r['matches'])*4>=3*int(r['length'])):
            pao[r['query']]=max(pao[r['query']],int(r['length']))
    for r in read(src/'wings.tsv.gz'):
        if close(r)<=20:
            flanks[r['query']]=max(flanks[r['query']],int(r['length']))
            if r['veto']=='1':denied.add(r['query'][:-1])
    for k,r in bd.items():
        if r['context_veto']=='1':veto.add(k)
        if r['exon']=='1' or tx[k] or k in veto:bodies.add(components[k])
    results=[]
    for k,h in sorted(loci.items()):
        r=bd[k]
        u,v=k+'L',k+'R'
        if (h['state']!='FULL' or int(r['missing']) or int(r['inverted'])<9 or r['expected']!='1'
            or int(h['first'])!=0 or int(h['last'])!=212):
            status='PARTIAL'
        elif components[k] in bodies:status='BODY_WARNING'
        elif pao[u] and pao[v]:status='PAO_BOTH'
        elif pao[u] or pao[v] or flanks[u] or flanks[v]:status='ADJACENT_REPEAT'
        elif r['wing_N']=='1' or u not in good or v not in good:status='AMBIGUOUS_ARM'
        elif r['annotated']!='1':status='NO_GENE_MAP'
        else:status='REVIEW'
        results.append([k,*(h[t] for t in ('assembly','contig','start','end','strand')),
                        r['old'],r['size'],species[h['assembly']],r['expected'],r['inverted'],
                        int(u in good),int(v in good),pao[u],pao[v],flanks[u],flanks[v],
                        int(k in denied),r['exon'],tx[k],r['annotated'],int(k in veto),
                        components[k],dual[k],status])
    write(d/'review.tsv',HEAD,results)
    categories='PARTIAL BODY_WARNING PAO_BOTH ADJACENT_REPEAT AMBIGUOUS_ARM NO_GENE_MAP REVIEW'.split()
    summary=[]
    for label in ['ALL',*sorted(set(r[1] for r in results))]:
        s=[r for r in results if label=='ALL' or r[1]==label]
        stats=Counter(r[-1] for r in s)
        summary.append([label,len(s),len({r[-3] for r in s}),*(stats[c] for c in categories),
                        len({r[-3] for r in s if r[-1]=='REVIEW'})])
    write(d/'background.tsv',['assembly','candidates','components',*categories,'review_blocks'],summary)
    print((d/'background.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

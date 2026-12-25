"""Compare at fixed alignment columns and condition on both preserved terminal segments."""
from family_profile import panel,mode,Counter,defaultdict,Path,sys,read,write
from family_group import collect,decode
from family_scan import GCF,GCA

LABELS=('yakuba','santomea')


def profiles(src,out):
    rows=list(read(src/'symbols.tsv'))
    expected={(r['id'],r['species'],r['component']) for r in panel(out)}
    if len(rows)!=len(expected) or {(r['id'],r['species'],r['component']) for r in rows}!=expected:
        raise ValueError('wrong representatives')
    if len({r['component'] for r in rows})!=len(rows):raise ValueError('duplicate component')
    for r in rows:
        symbols=r['symbols']
        if (set(symbols)-set('0123-') or len(symbols)!=212 or int(r['deletion_bp'])!=symbols.count('-')
                or int(r['insertion_bp'])<0):raise ValueError('bad projection')
    def by_species(species,omit=None):
        return [r['symbols'] for r in rows if r['id']!=omit and r['species']==species]
    def classify(letters):
        a,b=letters
        if '?' in letters:return 'UNRESOLVED'
        if a==b:return 'SAME'
        return 'GAP' if '-' in letters else 'SUBSTITUTION'
    data=[]
    modes=[mode(by_species(t)) for t in LABELS]
    for i,bases in enumerate(zip(*modes)):
        fixed=int(all(len(set(s[i] for s in by_species(t)))==1 for t in LABELS))
        data.append([i,*bases,classify(bases),fixed])
    write(out/'columns.tsv','position yakuba santomea difference fixed'.split(),data)
    scores=[]
    for r in rows:
        k,z=r['id'],r['symbols']
        a,b=[mode(by_species(t,k)) for t in LABELS]
        valid=[i for i,pair in enumerate(zip(a,b)) if '?' not in pair]
        u,v=[sum(z[i]!=x[i] for i in valid) for x in (a,b)]
        scores.append([k,r['species'],len(valid),u,v,'TIE' if u==v else LABELS[int(v<u)]])
    write(out/'holdout.tsv','id species columns mismatches_yakuba mismatches_santomea nearest'.split(),scores)
    print('Panel',Counter((r[3],r[4]) for r in data),'left out',Counter((r[1],r[-1]) for r in scores))


def grouped(src,name):
    hits=defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(read(src/name),1):
        hits[r['assembly']][r['contig']].append(decode(dict(r,id=i)))
    return hits


def compare(src,out):
    sizes=list(read(src/'profile_sha.tsv'))
    if len(sizes)!=1:raise ValueError('profile expected')
    length=int(sizes[0]['length'])
    groups=grouped(src,'sensitivity.tsv.gz')
    annotated=list(read(out/'candidates.tsv'))
    qrows=[]
    for t in (GCF['erecta'],GCA['erecta'],GCF['yakuba'],'droEre1','orena','santomea','teissieri'):
        group=groups.pop(t)
        primary=[r for r in annotated if r['assembly']==t]
        selected=[]
        for c,hs in group.items():selected.extend(collect(hs,length)[0])
        def agrees(h,r):
            return (h['contig']==r['contig'] and h['strand']==r['strand'] and
                    abs(h['start']-int(r['start']))<=8 and abs(h['end']-int(r['end']))<=8)
        matched=sum(any(agrees(h,r) for r in primary) for h in selected)
        qrows.append([t,len(primary),sum(r['state']=='FULL' for r in selected),
                      sum(r['state']=='PAIR' for r in selected),matched,
                      max((len(r['paired']) for values in group.values() for r in values),default=0)])
    if groups:raise ValueError('unrecognized sample')
    write(out/'cross_profile.tsv','assembly main full pair near_primary max_paired'.split(),qrows)
    print((out/'cross_profile.tsv').read_text())
    grouped_null=grouped(src,'shuffled.tsv.gz')
    null=[]
    meta=list(read(src/'queries.tsv'))
    if len(set(r['sha256'] for r in meta))!=102:raise ValueError('non-distinct controls')
    if [r['sha256'] for r in meta if r['species']=='santomea' and r['shuffled']=='0']!=[sizes[0]['sha256']]:
        raise ValueError('inconsistent sensitivity probe')
    for r in meta:
        group=grouped_null.pop(r['id'],{})
        length=int(r['length'])
        called=[collect(hits,length)[0] for hits in group.values()]
        null.append([r['id'],r['species'],r['shuffled'],len(group),
                     sum(bool(g) for g in called),sum(any(j['state']=='FULL' for j in g) for g in called)])
    if grouped_null:raise ValueError('extra control')
    write(out/'conditional.tsv','probe species shuffled hit_regions selected full'.split(),null)
    print('Randomized cores',Counter((s,n,x) for k,s,n,h,x,y in null))


if __name__=='__main__':
    sources=list(map(Path,sys.argv[1:]))
    profiles(*sources)
    compare(*sources)

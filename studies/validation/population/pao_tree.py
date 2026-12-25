"""Distance splits and directional sensitivity on common Pao columns."""
from collections import Counter,defaultdict
from itertools import combinations
from random import Random
from pao_live import Path,sys,read,write

SAMPLES=500
REGIONS={'whole':(0,7184),'left':(0,674),'right':(674,1348),'distal':(1348,7184)}


def nj(tips,distances):
    # Q-criterion on complete-case mismatch counts, common denominator.
    active=list(tips)
    d={frozenset(p):v for p,v in zip(combinations(active,2),distances)}
    tree=defaultdict(list)
    def get(a,b):return d[frozenset([a,b])]
    def connect(a,b):
        tree[a].append(b)
        tree[b].append(a)
    while len(active)>3:
        n=len(active)
        totals={a:sum(get(a,b) for b in active if a!=b) for a in active}
        q,x,y=min(((n-2)*get(a,b)-totals[a]-totals[b],a,b) for a,b in combinations(active,2))
        active.remove(x)
        active.remove(y)
        node='_'+str(n)
        for a in active:
            d[frozenset([node,a])]=(get(a,x)+get(a,y)-get(x,y))/2
        connect(node,x)
        connect(node,y)
        active.append(node)
    if len(active)!=3:raise ValueError('at least three copies required')
    for a in active:connect('_3',a)
    return dict(tree)


def partitions(tree):
    def leaves(node,previous):
        if len(tree[node])==1:return [node]
        return [k for t in tree[node] if t!=previous for k in leaves(t,node)]
    for a in sorted(tree):
        for b in sorted(tree[a]):
            if a>=b:continue
            x,y=sorted((sorted(leaves(a,b)),sorted(leaves(b,a))),key=lambda z:(len(z),z))
            yield a,b,','.join(x)+'|'+','.join(y),min(len(x),len(y))


def forced_losses(tree,x,y,carrier):
    # Place the root between x and y. Only the path to the one carrier
    # retains the state. Every side branch on this path needs one loss.
    def descend(node,parent):
        if node==carrier:return 0
        for child in tree[node]:
            if child!=parent:
                val=descend(child,node)
                if val is not None:return val+len(tree[node])-2
    a,b=descend(x,y),descend(y,x)
    if (a is None)==(b is None):raise ValueError('missing or duplicate carrier')
    return 1+(a if b is None else b)


def analyze(keys,columns,rng,lo,hi):
    pairs=list(combinations(keys,2))
    groups=defaultdict(Counter)
    counts=Counter()
    total=variable=informative=0
    for j in range(lo,hi):
        r=columns[j]
        types=Counter(r[k] for k in keys)
        if '.' in types:continue
        total+=1
        variable+=len(types)>1
        informative+=sum(u>1 for u in types.values())>=2
        groups[(j-lo)//50]['n']+=1
        for a,b in pairs:
            if r[a]!=r[b]:
                groups[(j-lo)//50][a,b]+=1
                counts[a,b]+=1
    if total<100 or len(groups)<4:raise ValueError('insufficient columns')
    mismatch=[counts[p] for p in pairs]
    tree=nj(keys,mismatch)
    support=Counter()
    blocks=[[g[p] for p in pairs] for g in groups.values()]
    for _ in range(SAMPLES):
        sample=[rng.choice(blocks) for _ in blocks]
        bootstrap=nj(keys,[sum(k) for k in zip(*sample)])
        support.update(split for _,_,split,n in partitions(bootstrap) if n>=2)
    def branch(x,p):
        if len(tree[x])==1:return x
        return '('+','.join(branch(y,x) for y in tree[x] if y!=p)+')'
    info=[len(keys),total,variable,informative,len(groups),branch('_3',None)+';']
    values=[[a,b,total,counts[a,b]] for a,b in pairs]
    return info,tree,support,values


def score(src,out):
    hosts=list(read(out/'hosts.tsv'))
    origins={r['id']:r for r in read(src/'origins.tsv')}
    columns=list(read(src/'symbols.tsv.gz'))
    if len(columns)!=7184 or [int(r['column']) for r in columns]!=list(range(7184)):
        raise ValueError('inconsistent alignment')
    if set(columns[0])!={'column',*origins}:raise ValueError('invalid tip names')
    for k in origins:
        counts=Counter(r[k] for r in columns)
        if set(counts)-set('.0123'):raise ValueError('invalid symbol')
        if 7184-counts['.']!=next(int(r['informative']) for r in read(src/'observed.tsv') if r['id']==k):
            raise ValueError('coverage mismatch')
    carrier,=[k for k,r in origins.items() if r['state']=='LONG_LIKE']
    rng=Random(230154)
    topology=[]
    roots=[]
    support=[]
    pairwise=[]
    for panel in ['anchored','reduced','conservative','exclusive']:
        keys=sorted(r['id'] for r in hosts if r[panel]=='1')
        for a,b in combinations(keys,2):
            x,y=origins[a],origins[b]
            if (x['target']==y['target'] and x['contig']==y['contig'] and
                    abs(int(x['a'])-int(y['a']))<=50000):
                raise ValueError('proximal host redundancy')
        if len(keys)<4:
            topology.append([panel,'whole',len(keys),'.','.','.','.',','.join(keys),'.','.'])
            continue
        for region,(lo,hi) in REGIONS.items():
            info,tree,splits,values=analyze(keys,columns,rng,lo,hi)
            pairwise.extend([[panel,region,*v] for v in values])
            ties=edges=0
            for x,y,side,n in partitions(tree):
                losses=forced_losses(tree,x,y,carrier)
                roots.append([panel,region,side,1,losses])
                if n>=2:support.append([panel,region,side,splits[side],SAMPLES])
                ties+=losses==1
                edges+=1
            topology.append([panel,region,*info,edges,ties])
    write(out/'trees.tsv',('panel segment n complete variable informative blocks unrooted '
            'root_edges ties').split(),topology)
    write(out/'splits.tsv','panel segment split frequency replicates'.split(),support)
    write(out/'roots.tsv','panel segment root_edge gains_only losses_only'.split(),roots)
    write(out/'pairs.tsv','panel segment first second shared mismatches'.split(),pairwise)
    print((out/'trees.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

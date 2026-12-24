"""Exact shared interruptions in aligned short repeats, for follow-up only."""
from collections import Counter
from math import factorial, comb
from pathlib import Path
import random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_period as period
from tevox_period import write, table
from tevox_ultrashort import profiles, fasta, mo

FIELDS = 'panel locus_id source mode length lag shared counts'.split()
OUTPUT = FIELDS[:-1]+['tail','priority']


def product(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def phase_distribution(n,pairs):
    """Number of labelled permutations with each possible count of matches.

    For each minor label choose j target slots and inject j matching carrier
    columns, then permute remaining columns. This counts each permutation
    with x matches C(x,j) times. Binomial inversion gives the distribution.
    """
    if not 1<=n<=63 or any(a<0 or b<0 for a,b in pairs) or any(sum(z)>n for z in zip(*pairs)):
        raise ValueError('invalid phase')
    moments = [1]
    for a,b in pairs:
        moments = product(moments,[comb(a,j)*comb(b,j)*factorial(j) for j in range(min(a,b)+1)])
    counts = [v*factorial(n-j) for j,v in enumerate(moments)]
    for j in reversed(range(len(counts))):
        for i in range(j):
            counts[i]-=counts[j]*comb(j,i)
    if min(counts)<0 or sum(counts)!=factorial(n):
        raise ArithmeticError('permutation count mismatch')
    return counts


def measure(ref,carrier,known=None):
    if len(ref)!=len(carrier) or not 1<=len(ref)<=63:
        raise ValueError('require aligned short fragments')
    lag = min(period.rate(ref)[2],default=0) if known is None else known
    observed,phases = 0,[]
    for i in range(lag):
        a,b = ref[i::lag],carrier[i::lag]
        modal,count = Counter(a).most_common(1)[0]
        labels = set(a)-{modal} if count>len(a)/2 else set()
        observed+=sum(x==y and x in labels for x,y in zip(a,b))
        pairs = sorted((a.count(z),b.count(z)) for z in labels)
        phases.append(','.join(map(str,[len(a),*(v for p in pairs for v in p)])))
    return lag,observed,'/'.join(phases) or '.'


def evaluate(length,lag,shared,features):
    if not 1<=length<=63 or not 0<=lag<=12:
        raise ValueError('invalid length or lag')
    if not lag:
        if features!='.' or shared!=0:
            raise ValueError('features without period')
        return '.',0
    dist = [1]
    parts = features.split('/')
    if len(parts)!=lag:
        raise ValueError('missing phase')
    for i,part in enumerate(parts):
        n,*values = map(int,part.split(','))
        if n!=len(range(i,length,lag)) or len(values)%2 or len(values)>6 or 2*sum(values[::2])>=n:
            raise ValueError('inconsistent phase')
        dist = product(dist,phase_distribution(n,list(zip(values[::2],values[1::2]))))
    if not 0<=shared<len(dist) or not dist[shared]:
        raise ValueError('impossible observed count')
    tail,total = sum(dist[shared:]),sum(dist)
    return f'{tail/total:.9g}',int(shared>=2 and 20*tail<=total)


def unanimous(groups):
    called = [b for b in groups.values() if b in 'ACGT']
    return called[0] if len(called)>=2 and len(set(called))==1 else '.'


def simulate():
    rng = random.Random(180654)
    def drift(seq,p):
        return ''.join(rng.choice('ACGT'.replace(x,'')) if rng.random()<p else x for x in seq)
    for n in [24,32,40,56]:
        for j in range(128):
            k = rng.randint(3,12)
            unit = ''.join(rng.choices('ACGT',weights=[3,2,2,3],k=k))
            motif = (unit*n)[:n]
            p = (.08,.16)[j%2]
            ref,other = drift(motif,p),drift(motif,p)
            key = f'M{n}_{j:03d}'
            for label,ancestor in [('sibling',ref),('independent',other)]:
                parent = drift(ancestor,.04)
                a,b = drift(parent,.04),drift(parent,.04)
                carrier = ''.join(x if x==y else '.' for x,y in zip(a,b))
                for mode,lag in [('inferred',None),('known',k)]:
                    yield ['paired',key,label,mode,n,*measure(ref,carrier,lag)]


def inspect(name,alleles,library,src):
    loci = mo.alleles(alleles)
    obs = {r['locus_id']:r for r in table(src/name/'observations.tsv')}
    calls = {r['locus_id']:r for r in table(src/name/'summary.tsv')}
    if obs.keys()!=loci.keys() or obs.keys()!=calls.keys():
        raise ValueError('panel mismatch')
    for r in table(src/name/'features.tsv'):
        k = r['locus_id']
        if calls[k]['original'] not in period.ELIGIBLE and obs[k]['diagnostic']!='1':
            continue
        a,b = int(r['qs']),int(r['qe'])
        if not 1<=b-a<=63:
            raise ValueError('expected a short match')
        ref = library[r['reference']][int(r['rs']):int(r['rs'])+b-a]
        if r['strand']=='-':
            ref = ref.translate(str.maketrans('ACGT','TGCA'))[::-1]
        check = period.observe(k,loci[k],ref,obs[k]['diagnostic']=='1')
        if list(map(str,check))!=list(obs[k].values()):
            raise ValueError('alleles or reference changed at '+k)
        cols,_ = profiles(loci[k],False)
        carrier = ''.join(map(unanimous,cols[a:b]))
        yield [name,k,calls[k]['disposition'],'inferred',len(ref),*measure(ref,carrier)]


def score(src,out):
    rows = []
    counts = Counter()
    for r in table(src/'counts.tsv',FIELDS):
        n,lag,x = [int(r[z]) for z in ('length','lag','shared')]
        tail,flag = evaluate(n,lag,x,r['counts'])
        rows.append([*[r[z] for z in FIELDS[:-1]],tail,flag])
        if r['panel']=='paired':
            for size in (str(n),'ALL'):
                counts[r['source'],r['mode'],size,'total']+=1
                counts[r['source'],r['mode'],size,'period']+=int(lag>0)
                counts[r['source'],r['mode'],size,'flag']+=flag
    stats = []
    for mode in ('inferred','known'):
        for label in ('sibling','independent'):
            for size in ('24','32','40','56','ALL'):
                totals = [counts[label,mode,size,z] for z in ('total','period','flag')]
                if totals[0]!=(512 if size=='ALL' else 128):
                    raise ValueError('wrong paired cohort size')
                stats.append([mode,label,size,*totals])
    write(out/'interruptions.tsv',OUTPUT,rows)
    write(out/'paired.tsv','mode source length total period priority'.split(),stats)


def live(base,src,bench,out):
    from tempfile import TemporaryDirectory
    out.mkdir()
    data = list(simulate())
    with TemporaryDirectory() as tmp:
        root = base/'a17/genome'
        path = Path(tmp)/'all'
        lines = (root/'alleles.tsv').read_text().splitlines()
        path.write_text('\n'.join(lines+(root/'rescue/alleles.tsv').read_text().splitlines()[1:])+'\n')
        ids = {r['locus_id'] for r in table(src/'strict/summary.tsv')}
        strict = Path(tmp)/'strict'
        strict.write_text('\n'.join([lines[0]]+[s for s in lines[1:] if s.split()[0] in ids])+'\n')
        lib = dict(fasta(base/'a15/mosaic/raw3/library.fa'))
        for name,inputs in [('trim',base/'a16/trim/alleles.tsv'),('genome',path),('strict',strict)]:
            data.extend(inspect(name,inputs,lib,src))
    data.extend(inspect('holdout',bench/'alleles.tsv',dict(fasta(bench/'library.fa')),src))
    write(out/'counts.tsv',FIELDS,data)
    score(out,out)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

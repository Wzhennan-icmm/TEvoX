"""Check contradictory quartet votes without arbitrary tree tie breaking."""
from collections import Counter,defaultdict
from random import Random
from pao_tree import read,write,Path,sys,REGIONS


def votes(keys,row):
    groups=defaultdict(list)
    for k in keys:
        if row[k]=='.':return None
        groups[row[k]].append(k)
    if len(groups)==2 and all(len(g)==2 for g in groups.values()):
        return tuple(sorted(next(g for g in groups.values() if keys[0] in g)))[1]
    return None


def wins(c):
    if not c:return '.'
    n=max(c.values())
    best=[k for k,v in c.items() if n==v]
    return best[0] if n>0 and len(best)==1 else '.'


def scores(src,out):
    keys=sorted(r['id'] for r in read(out/'hosts.tsv') if r['conservative']=='1')
    if len(keys)!=4 or keys[0]!='F0014':raise ValueError('expected focal quartet')
    matrix=list(read(src/'symbols.tsv.gz'))
    rng=Random(230923)
    rows=[]
    sites=[]
    for region,(lo,hi) in REGIONS.items():
        blocks=defaultdict(Counter)
        tally=Counter()
        for j in range(lo,hi):
            r=matrix[j]
            if any(r[k]=='.' for k in keys):continue
            block=blocks[(j-lo)//50]
            partner=votes(keys,r)
            if partner:
                tally[partner]+=1
                block[partner]+=1
                if region=='whole':sites.append([j,partner])
        if len(blocks)<4:raise ValueError('inadequate coverage')
        values=list(blocks.values())
        omit=Counter(wins(tally-v) for v in values)
        bootstrap=Counter()
        for _ in range(1000):
            trial=Counter()
            for _ in values:trial.update(rng.choice(values))
            bootstrap[wins(trial)]+=1
        for k in keys[1:]+['.']:
            rows.append([region,k,tally[k],sum(tally.values()),sum(v[k]>0 for v in values),
                         omit[k],len(values),bootstrap[k]])
    write(out/'quartet.tsv',('segment partner two_by_two total_informative voting_blocks '
          'jackknife_winner blocks wins_of_1000').split(),rows)
    write(out/'votes.tsv',['position','partner'],sites)
    print((out/'quartet.tsv').read_text())


if __name__=='__main__':
    scores(*map(Path,sys.argv[1:]))

"""Conditional cut classifier experiment. Distal and return geometry are assumed."""
from collections import Counter,defaultdict
from pathlib import Path
import random
import subprocess
import sys
import empty
from empty_map import read,write,INNER

TRUTH='locus_id category state start end'.split()
CLASS=('joined','retained','remnant','replacement','one_side','unknown')


def generate(d,engine):
    rng=random.Random(341524)
    def dna(length):
        return ''.join(rng.choice('ACGT') for _ in range(length))
    def mutate(seq,p):
        return ''.join(c if rng.random()>=p else rng.choice('ACGT'.replace(c,'')) for c in seq)
    jobs=[]
    truth=[]
    for i in range(32):
        left,right,body=dna(250),dna(250),dna(100)
        source={g:(mutate(left,0.065),mutate(right,0.065),mutate(body,0.065)) for g in INNER[:4]}
        l,r=mutate(left,0.10),mutate(right,0.10)
        retained=mutate(body,0.10)
        for j,category in enumerate(CLASS):
            locus='T%03d_%s'%(i,category)
            truth.append((locus,category,'J' if j==0 else 'F' if j==1 else '?',800,900 if j==1 else 800))
            center=('',retained,retained[:20],dna(100),'','N')[j]
            target=dna(550)+l+center+(dna(250) if j==4 else r)+dna(550)
            lp=800+rng.randint(-25,25)
            rp=800+len(center)+rng.randint(-25,25)
            for donor,(a,b,c) in source.items():
                jobs.append(' '.join((locus,donor,a,b,target,str(lp),str(rp),
                                      source['droYak2'][2],source['droEre1'][2])))
    req='\n'.join(jobs)+'\n'
    proc=subprocess.run([engine],input=req,text=True,stdout=subprocess.PIPE,check=True)
    stats=[]
    for t in proc.stdout.splitlines():
        key,g,*values=t.split()
        stats.append((key,'test',g,*values))
    write(d/'simtruth.tsv',TRUTH,truth)
    write(d/'simprox.tsv',empty.METRICS,stats)


def score(d,out):
    records=defaultdict(list)
    for r in read(d/'simprox.tsv'):
        records[r['locus_id']].append(r)
    src={g:{'start':'0','end':'100' if g in empty.CARRIER else '0'} for g in INNER[:4]}
    totals=defaultdict(Counter)
    results=[]
    for r in read(d/'simtruth.tsv'):
        k=r['locus_id']
        data={'target':'test','result':'PAIRED','sources':empty.joined(src),'strand':'+','contig':'pseudo'}
        rec=dict(zip(empty.CALL_FIELDS,(k,'test',*empty.assign(data,records[k],src,set(src)))))
        ok=rec['rank']=='SUPPORTED'
        c=totals[r['category']]
        c['n']+=1
        if ok:
            c['accepted']+=1
            correct=rec['state']==r['state'] and all(abs(rec[t]-int(r[t]))<=5 for t in ('start','end'))
            c['true' if correct else 'wrong']+=1
        elif rec['rank']!='.':
            c['review']+=1
        results.append((k,r['state'],rec['state'],rec['reason'],rec['start'],rec['end']))
    write(out/'simdetail.tsv','locus_id truth call reason start end'.split(),results)
    keys='n accepted true wrong review'.split()
    write(out/'simulation.tsv',['category']+keys,[(a,*(totals[a][k] for k in keys)) for a in CLASS])


if __name__=='__main__':
    if len(sys.argv)==4:
        generate(Path(sys.argv[1]),Path(sys.argv[3]))
    score(*map(Path,sys.argv[1:3]))

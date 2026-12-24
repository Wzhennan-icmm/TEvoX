"""Independent, matched repeat challenge and alpha.18 reference ablation."""
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT/'scripts'),str(Path(__file__).resolve().parent.parent/'breakpoint')]
import tevox_replicate as tool
import interruptions as old
from tevox_relic import write

TRUTH = 'locus_id length source target single18 one19'.split()
PANELS = ['matched','stress']
STAGES = ['single18','one19','multi19','panel19']


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def copies(rng,template,rate,stress):
    result = []
    for _ in range(7):
        seq = mutate(rng,template,rate)
        if stress:
            # Different missing alignment columns in each physical copy.
            seq = ''.join(x if rng.random()>=.055 else '-' for x in seq)
        result.append(seq)
    return result


def mutate(rng,s,p):
    return ''.join(rng.choice('ACGT'.replace(x,'')) if rng.random()<p else x for x in s)


def single(a,b,seq):
    q = tool.consensus([a,b],2,True)
    # Keep the alignment grid for the new ablation, so missing sites cannot change phase.
    check = tool.evaluate(len(seq),1,*tool.measure(q,[seq],1),1)
    if '-' in seq:
        # The legacy reference test requires a gap-free string.
        q = ''.join(x for x,r in zip(q,seq) if r!='-')
        seq = seq.replace('-','')
    baseline = old.evaluate(len(seq),*old.measure(seq,q))[1]
    return baseline,int(check[-1]=='PRIORITY')


def experiment(stress):
    rng = random.Random(190713 if stress else 190712)
    cases = []
    for n in (24,32,40,56):
        for j in range(128):
            k = rng.randint(3,12)
            motif = ''.join(rng.choices('ACGT',weights=(3,2,2,3),k=k))
            repeat = (motif*n)[:n]
            p = [.08,.16][j%2]
            rate = [.12,.20][(j//2)%2]
            ref,other = mutate(rng,repeat,p),mutate(rng,repeat,p)
            blocks = {'A':copies(rng,ref,rate,stress)}
            if stress:
                blocks['B'] = copies(rng,mutate(rng,repeat,p),rate,True)
            for label,ancestor in [('shared',ref),('independent',other)]:
                parent = mutate(rng,ancestor,.04)
                a,b = mutate(rng,parent,.04),mutate(rng,parent,.04)
                cases.append((n,label,a,b,blocks))
    rng.shuffle(cases)
    for i,(n,label,a,b,blocks) in enumerate(cases):
        key = 'D%04d'%i
        truth = [key,n,label,'A' if label=='shared' else '.',*single(a,b,blocks['A'][0])]
        panel = [[key,g,g,'.','query',s] for g,s in [('q1',a),('q2',b)]]
        for fam,seqs in blocks.items():
            for j,s in enumerate(seqs):
                block = fam+str(j)
                panel.append([key,block,block,fam,'copy',s])
                if not j:
                    panel.append([key,block+'dup',block,fam,'copy',s])
        yield truth,panel


def live(out):
    for name in PANELS:
        with TemporaryDirectory(dir=out) as tmp:
            path = Path(tmp)/'panel.gz'
            truth = []
            with gzip.open(path,'wt') as f:
                w = csv.writer(f,delimiter='\t',lineterminator='\n')
                w.writerow(tool.INPUT)
                for t,rows in experiment(name=='stress'):
                    w.writerows(rows)
                    truth.append(t)
            write(out/(name+'.truth.tsv'),TRUTH,truth)
            run = out/name
            run.mkdir()
            tool.prepare(path,run,True)
            tool.replay(run)
    score(out,out)


def score(src,out):
    stats,changes = [],[]
    for name in PANELS:
        truth = list(read(src/(name+'.truth.tsv')))
        calls = defaultdict(dict)
        for r in read(out/name/'summary.tsv'):
            if int(r['blocks'])!=7 or int(r['copies'])!=8:
                raise ValueError('incorrect duplicate collapse')
            calls[r['locus_id']][r['family']] = r
        if len(truth)!=1024 or len(calls)!=len(truth) or set(calls)!={r['locus_id'] for r in truth}:
            raise ValueError('invalid holdout')
        counts = defaultdict(Counter)
        for t in truth:
            k = t['locus_id']
            candidates = calls[k]
            if set(candidates)!=({'A'} if name=='matched' else {'A','B'}):
                raise ValueError('family mismatch')
            priority = [f for f,r in candidates.items() if r['priority']=='1']
            passed = [f for f,r in candidates.items() if r['decision']=='COPY_REVIEW']
            predictions = ['A' if t[s]=='1' else '.' for s in STAGES[:2]]
            predictions+=[x[0] if len(x)==1 else '.' for x in [priority,passed]]
            positive = t['source']=='shared'
            for stage,pred in zip(STAGES,predictions):
                for length in (t['length'],'all'):
                    c = counts[stage,t['source'],length]
                    c['n']+=1
                    c['hit']+=pred!='.'
                    c['wrong']+=positive and pred not in ('.',t['target'])
            yes = [x!='.' and (not positive or x==t['target']) for x in predictions]
            for j in (0,1):
                for i in (2,3):
                    counts[STAGES[j],STAGES[i],t['source']][int(yes[j]),int(yes[i])]+=1
        for label in ('shared','independent'):
            for n in ('24','32','40','56','all'):
                for stage in STAGES:
                    c = counts[stage,label,n]
                    if c['n']!=(128 if n!='all' else 512):
                        raise ValueError('wrong stratum size')
                    called = c['hit']-c['wrong']
                    stats.append([name,label,n,stage,c['n'],called,c['wrong'],f"{called/c['n']:.6f}"])
            for a in STAGES[:2]:
                for b in STAGES[2:]:
                    c = counts[a,b,label]
                    changes.append([name,label,a,b,c[1,1],c[0,1],c[1,0],c[0,0]])
    write(out/'performance.tsv','panel source length method total calls incorrect_family rate'.split(),stats)
    write(out/'changes.tsv','panel source baseline method both new_only old_only neither'.split(),changes)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

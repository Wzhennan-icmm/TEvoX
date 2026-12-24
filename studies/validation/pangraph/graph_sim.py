"""Regenerate paired structural challenges or audit archived graph transfers."""
import argparse
from collections import Counter,defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import random
import shutil
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_graph as tg

SEEDS = dict(initial=21921107, blind=21921109)
RATES = (16,24,32)
CASES = ('intact','insert','gap','duplicate','inverted','mixed','displaced','periodic','indel')
POSITIVE = {'intact','indel'}
TRUTH = 'locus_id case divergence sample expected donor_group'.split()
METRICS = ('mode case divergence loci exact_loci wrong_loci unresolved_loci targets '
           'local_exact local_wrong supported_exact supported_wrong supported_missing').split()
FILES = ('paths','features','anchors','sample','summary','network')


def panel(seed):
    rng = random.Random(seed)
    windows,anchors,truth = [],[],[]

    def dna(n):
        return ''.join(rng.choices('ACGT',weights=(3,2,2,3),k=n))

    def mutate(s,p):
        return ''.join(rng.choice('ACGT'.replace(b,'')) if rng.random()<p else b for b in s)

    for rate in RATES:
        p = rate/100
        stem = .375*p
        branch = (p-stem)/(1-4*stem/3)
        for j in range(10):
            root = dna(384)
            node = mutate(root,stem)
            near = mutate(root,.025)
            donors = [('a','a','pivot',mutate(root,.05)),
                      ('b','b','near',mutate(near,.025)),
                      ('c','b','near',mutate(near,.025)),
                      ('d','d','bridge',mutate(node,.035))]
            # Generate target windows BEFORE perturbing them. Vary length, strand
            # and true cut independently of the nominal target midpoint.
            targets = []
            for i in range(2):
                cut = rng.choice([x for x in range(120,193) if abs(x-156)>6])
                s = mutate(node,branch)[192-cut:192-cut+312]
                z = '-' if (j+i)%2 else '+'
                targets.append((s,cut,z,rng.randrange(500,6000)))
            for case in CASES:
                key = f'{case}.{rate:02}.{j:02}'
                for t,g,role,s in donors:
                    if case=='periodic':
                        s = 'ATC'*128
                    windows.append([key,t,g,role,'donor',0,'+',192,'OPEN',s])
                for i,(s,cut,z,start) in enumerate(targets):
                    if case=='insert':
                        s = s[:cut]+dna(48)+s[cut:]
                    elif case=='gap':
                        s = s[:cut-6]+'N'*12+s[cut+6:]
                    elif case=='duplicate':
                        s = s+dna(20)+s
                    elif case=='inverted':
                        s = s.translate(tg.COMP)[::-1]
                    elif case=='mixed':
                        s = (s[:cut]+dna(len(s)-cut)) if i==0 else (dna(cut)+s[cut:])
                    elif case=='periodic':
                        s = 'ATC'*104
                    elif case=='indel':
                        m = rng.randint(1,3)
                        if i==0:
                            s = s[:cut-43]+dna(m)+s[cut-43:]
                            cut+=m
                        else:
                            s = s[:cut+43]+s[cut+43+m:]
                    # Alias has the same physical coordinates, group and sequence.
                    for t in (('t0','alias') if i==0 else ('t1',)):
                        g = 'g'+str(i)
                        windows.append([key,t,g,'external','contig',start,z,len(s)//2,'OPEN',s])
                        truth.append([key,case,rate,t,cut if case in POSITIVE else -1,g])
                        shift = 48 if case=='insert' else 0
                        for arm,lo,hi in [('left',-84,-28),('right',28+shift,84+shift),
                                           ('outer',88+shift,116+shift)]:
                            u,v = cut+lo,cut+hi
                            if z=='-':
                                u,v = len(s)-v,len(s)-u
                            contig = 'other' if arm=='outer' and case=='displaced' else 'contig'
                            anchors.append([key,t,arm,contig,start+u,start+v,z,'RETURN'])
    return windows,anchors,truth


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def audit(data,out):
    windows,anchors,truth = data
    model = read(out/'paths.tsv')
    if len(windows)!=len(model):
        raise ValueError('bad path count')
    for original,path in zip(windows,model):
        if (sha256(original[-1].encode()).hexdigest()!=path['sha256'] or
                list(map(str,original[:-1]))!=[path[k] for k in tg.META]):
            raise ValueError('regenerated path mismatch')
    if [list(map(str,x)) for x in anchors]!=[list(r.values()) for r in read(out/'anchors.tsv')]:
        raise ValueError('regenerated anchors differ')
    tg.write(out/'truth.tsv',TRUTH,truth)
    answers = {(r['locus_id'],r['mode'],r['sample']):r for r in read(out/'sample.tsv')}
    labels = {(k,t):v for k,c,r,t,v,g in truth}
    stats = defaultdict(Counter)
    for row in read(out/'summary.tsv'):
        key,m = row['locus_id'],row['mode']
        case,rate,num = key.split('.')
        both = [answers[key,m,t] for t in ('t0','t1')]
        alias = answers[key,m,'alias']
        if any(alias[k]!=both[0][k] for k in alias if k!='sample'):
            raise ValueError('technical alias changed the outcome')
        if int(row['groups'])!=sum(r['decision']=='SUPPORTED' for r in both):
            raise ValueError('group count mismatch')
        for band in (rate,'all'):
            counts = stats[m,case,band]
            counts['loci']+=1
            exact = 0
            for r in both:
                counts['targets']+=1
                correct = labels[key,r['sample']]==int(r['offset']) and int(r['offset'])>=0
                if r['local']=='PASS':
                    counts['local_exact' if correct else 'local_wrong']+=1
                if r['decision']=='SUPPORTED':
                    counts['supported_exact' if correct else 'supported_wrong']+=1
                    exact+=int(correct)
                else:
                    counts['supported_missing']+=1
            if m=='linear':
                # Same per-target geometry. Use two groups as a counterfactual
                # comparator only. A single-source mode is never a locus call.
                resolved = int(row['groups'])>=2
            else:
                resolved = row['decision']=='MULTI_GROUP_REVIEW'
            counts['unresolved_loci' if not resolved else 'exact_loci' if exact==2 else 'wrong_loci']+=1
    tg.write(out/'metrics.tsv',METRICS,
             ([*k,*(stats[k][f] for f in METRICS[3:])] for k in sorted(stats)))


def run(out,src=None):
    out.mkdir(parents=True)
    for name,seed in SEEDS.items():
        data = panel(seed)
        dest = out/name
        if src:
            tg.run(None,None,dest,src/name)
        else:
            with TemporaryDirectory(dir=out) as tmp:
                d = Path(tmp)
                tg.write(d/'w',tg.WINDOWS,data[0])
                tg.write(d/'a',tg.ANCHORS,data[1])
                tg.run(d/'w',d/'a',d/'raw',first_tie=True)
                dest.mkdir()
                for f in FILES:
                    shutil.copyfile(d/'raw'/(f+'.tsv'),dest/(f+'.tsv'))
        audit(data,dest)
        if src:
            for f in (*FILES,'metrics','truth'):
                file = f+'.tsv'
                if (src/name/file).read_bytes()!=(dest/file).read_bytes():
                    raise ValueError('changed '+name+'/'+file)
        print(name,flush=True)
        for r in read(dest/'metrics.tsv'):
            if r['divergence']=='all' and r['mode'] in ('linear','graph'):
                print(*r.values(),flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--replay',type=Path)
    args = p.parse_args()
    run(args.output,args.replay)

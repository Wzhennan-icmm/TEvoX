"""Frozen continuity evaluation panels. Run from the TEvoX root."""
from pathlib import Path
import csv
import random
import subprocess
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'breakpoint'))
from distal_live import NEAR, FAR, fasta, write, DONORS, WINDOWS
from tevox_host import prepare

PANELS = 'near far long join broken duplicate markers interrupted'.split()
NEW = 'intact inserted doubled replaced unrelated'.split()


def simulated(blind=False):
    rng = random.Random(193371 if blind else 180417)

    def dna(n):
        return ''.join(rng.choices('ACGT',weights=(3,2,2,3) if blind else None,k=n))

    def mutate(s,p):
        return ''.join(rng.choice('ACGT'.replace(c,'')) if rng.random()<p else c for c in s)

    def indel(x):
        # Edit 42..95 bases away from the cut on an oriented arm.
        pos = rng.randint(42,95)
        n = rng.randint(1,3)
        return x[:pos]+(dna(n)+x[pos:] if rng.random()<.5 else x[pos+n:])

    donors,truth = [],[]
    targets = {t:[] for t in (NEW if blind else PANELS[3:6])}
    for div in ((25,30,35,40) if blind else (10,20,30)):
        for i in range(12):
            k = ('hold' if blind else 'sim')+'%02d.%02d'%(div,i)
            p = rng.randrange(180,260) if blind else rng.randrange(84,156)
            a = dna(440 if blind else 240)
            for g in range(3):
                b = mutate(a,.04)
                donors.append((k,'ref'+str(g),b[:p],b[p:]))
            t = mutate(a,div/100)
            if blind:
                left = indel(t[:p][::-1])[::-1]
                t = left+indel(t[p:])
                p = len(left)
                test = (t,t[:p]+dna(54)+t[p:],t+dna(16)+t,t[:p-12]+dna(24)+t[p+12:],dna(len(t)))
            else:
                test = (t,t[:p]+dna(60)+t[p:],t+dna(16)+t)
            for j,(name,s) in enumerate(zip(targets,test)):
                targets[name].append((k,name,'chr',0,'+',s))
                truth.append((name,k,name,div,p if j==0 else '.'))
    return donors,targets,truth


def tables(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def run(scanner,dest,name,donors,windows,n,prior=None):
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        d = Path(tmp)
        write(d/'donors',DONORS,donors)
        write(d/'targets',WINDOWS,windows)
        if prior is not None:
            # Recreate the original 48-bp donor representation before extension.
            old = {(r['locus_id'],r['target']):r['fingerprint']
                   for r in tables(prior/name/'features.tsv')}
            current = {(m[0],m[1]):m[9] for m,_ in prepare(d/'donors',d/'targets',n)}
            if old!=current:
                raise ValueError('changed baseline inputs at '+name)
        cmd = [sys.executable,'-B','scripts/tevox_'+scanner+'.py','--donors',d/'donors',
               '--windows',d/'targets','--draws',str(n),'--output',dest/name]
        subprocess.run(cmd,check=True)


def baseline(dest):
    dest.mkdir()
    donors,targets,truth = simulated(True)
    for name,windows in targets.items():
        run('host',dest,name,donors,windows,999)


def live(src,old,base,dest):
    dest.mkdir()
    truth = []
    seq = dict(fasta(src/'outer.fa'))
    meta = {x['target']:x for x in tables(src/'outer.tsv')}
    cuts = {g:p-int(meta[g]['a']) for g,p in NEAR.items()}
    if any(len(s)!=6000 for s in seq.values()) or any(meta[g]['strand']!='+' for g in NEAR):
        raise ValueError('invalid oriented windows')

    def donor(k,g,p):
        return k,g,seq[g][p-228:p],seq[g][p:p+228]

    def target(k,t):
        r = meta[t]
        return k,t,r['contig'],int(r['a'])+1800,r['strand'],seq[t][1800:4200]

    for name,taxa in [('near',NEAR),('far',FAR),('long',['droYak2','droEre1'])]:
        if name=='near':
            d = [donor(g,t,p) for g in NEAR for t,p in cuts.items() if g!=t]
            w = [target(g,g) for g in NEAR]
        else:
            d = [donor('MARINA',t,p) for t,p in cuts.items()]
            w = [target('MARINA',t) for t in taxa]
        run('continuity',dest,name,d,w,499,old)
        truth.extend([(name,k,g,'.',NEAR.get(g,'.')) for k,g,*_ in w])

    from distal_landmarks import hits,locate
    links = hits(src/'outer.fa')
    d,w,interrupted = [],[],[]
    for r in tables(old/'markers.tsv'):
        k,t,p,x,j = r['locus_id'],r['target'],int(r['dm6_offset']),int(r['target_offset']),int(r['test_cut'])
        if locate(links,'dm6',t,p)!=x:
            raise ValueError('marker projection changed')
        d.extend(donor(k,g,locate(links,'dm6',g,p)) for g in NEAR)
        s = seq[t][x-j:x-j+840]
        w.append((k,t,'window',0,'+',s))
        interrupted.append((k,t,'window',0,'+',s[:j]+seq[t][100:196]+s[j:]))
        truth.extend([('markers',k,t,'.',j),('interrupted',k,t,'.','.')])
    run('continuity',dest,'markers',d,w,999,old)
    run('continuity',dest,'interrupted',d,interrupted,999,old)
    for blind in [False,True]:
        d,targets,labels = simulated(blind)
        truth.extend(labels)
        for name,windows in targets.items():
            run('continuity',dest,name,d,windows,999,base if blind else old)
    write(dest/'truth.tsv','panel locus_id target divergence expected'.split(),truth)
    rows = []
    for name in PANELS+NEW:
        for r in tables((old if name in PANELS else base)/name/'summary.tsv'):
            rows.append((name,r['locus_id'],r['target'],r['candidate'],r['decision']))
    write(dest/'baseline.tsv','panel locus_id target candidate decision'.split(),rows)


if __name__=='__main__':
    {'baseline':baseline,'live':live}[sys.argv[1]](*map(Path,sys.argv[2:]))

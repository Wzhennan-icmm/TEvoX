"""Independent error controls with randomized hosts and a duplicated-background challenge."""
import sys
from collections import Counter,defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import random
import subprocess
from read_live import read,write,FIELDS
from orth_map import rc
import tevox_reads as tr


def generate(d):
    rng=random.Random(220381)
    def dna(n):return ''.join(rng.choices('ACGT',k=n))
    def noisy(x):
        seq=[]
        for b in x:
            z=rng.random()
            if z<.04:continue
            if z<.09:seq.append(rng.choice('ACGT'))
            seq.append(rng.choice('ACGT'.replace(b,'')) if .09<=z<.12 else b)
        return ''.join(seq)
    truth=[]
    with (d/'ref.fa').open('w') as ref,(d/'sample.fa').open('w') as sample:
        for i in range(30):
            for scenario in ('intact','empty','alternate_long','alternate_short','wrong_body',
                             'split_host','duplicate_host','one_molecule'):
                l,r,core=dna(3000),dna(3000),dna(212)
                code='x'+str(len(truth))
                long=scenario not in ('empty','alternate_long')
                s=l+(core if long else '')+r
                print('>'+code,s,sep='\n',file=ref)
                if scenario=='duplicate_host':print('>other'+code,s,sep='\n',file=ref)
                truth.append([code,scenario,i,3000,3212 if long else 3000])
                for j in range(6):
                    label=code+'/'+str(0 if scenario=='one_molecule' else j)
                    q=label+'/'+str(5000*j)+'_'+str(5000*j+3100)
                    body=core if scenario=='alternate_long' else '' if scenario in ('empty','alternate_short') else (
                         dna(212) if scenario=='wrong_body' else core)
                    x=l[-rng.randrange(800,2200):]+body+(dna(1800) if scenario=='split_host'
                                                        else r[:rng.randrange(800,2200)])
                    seq=noisy(x)
                    print('>'+q,rc(seq) if j%2 else seq,sep='\n',file=sample)
    write(d/'targets.tsv',tr.TARGET,((k,k,a,b) for k,_,_,a,b in truth))
    write(d/'truth.tsv','id scenario founder start end'.split(),truth)


def live(dest):
    dest.mkdir()
    with TemporaryDirectory(dir=dest) as tmp:
        d=Path(tmp)
        generate(d)
        for t in ['targets.tsv','truth.tsv']:(dest/t).write_bytes((d/t).read_bytes())
        cmd=['minimap2','-t','2','-x','map-pb','-c','--eqx','-N','10','-p','0.5',
             d/'ref.fa',d/'sample.fa']
        raw=subprocess.check_output(cmd,text=True)
        write(dest/'map.tsv.gz',FIELDS,([x[k] for k in FIELDS] for x in tr.paf(raw.splitlines())))
    replay(dest,dest)


def replay(src,dest):
    dest.mkdir(exist_ok=True)
    tr.run(src/'targets.tsv',read(src/'map.tsv.gz'),dest)
    truth={r['id']:r['scenario'] for r in read(src/'truth.tsv')}
    stats=defaultdict(Counter)
    for row in read(dest/'summary.tsv'):
        stats[truth.pop(row['id'])][row['status']]+=1
    if truth:raise ValueError('incomplete test set')
    calls='SUPPORTED DISCORDANT SPAN_ONLY NO_SUPPORT'.split()
    write(dest/'metrics.tsv',['scenario','n',*calls],
          ([k,sum(c.values()),*(c[t] for t in calls)] for k,c in sorted(stats.items())))
    print((dest/'metrics.tsv').read_text())


if __name__=='__main__':
    {'live':live,'replay':replay}[sys.argv[1]](*map(Path,sys.argv[2:]))

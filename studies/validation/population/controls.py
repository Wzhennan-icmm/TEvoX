"""Diagnostic mixtures in independent simulated host sequences."""
from collections import Counter,defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import random
import subprocess
import sys
from links import tr,mx

N=20
SCENARIOS={
    'mixed_8_8':'WITHIN_SAMPLE','mixed_12_4':'WITHIN_SAMPLE','mixed_13_3':'WITHIN_SAMPLE',
    'pure_long':'LONG_OBSERVED','pure_short':'SHORT_OBSERVED','separate':'BETWEEN_SAMPLES',
    'one_molecule':'REVIEW','one_strand':'REVIEW','two_records':'REVIEW',
    'shifted':'REVIEW','duplicate':'UNRESOLVED','foldback':'REVIEW'
}


def generate(d,holdout=False):
    rng=random.Random(2307241 if not holdout else 772133)
    def dna(n):return ''.join(rng.choices('ACGT',k=n))
    def noisy(x):
        seq=[]
        for c in x:
            z=rng.random()
            if z<.04:continue
            if z<.09:seq.append(rng.choice('ACGT'))
            seq.append(c if z>=.12 or z<.09 else rng.choice('ACGT'.replace(c,'')))
        return ''.join(seq)
    targets=[]
    truth=[]
    metadata=[]
    with (d/'reference.fa').open('w') as ref, gzip.open(d/'reads.fa.gz','wt',compresslevel=1) as reads:
        scenarios=list(SCENARIOS)*(10 if holdout else N)
        rng.shuffle(scenarios)
        for i,tag in enumerate(scenarios):
            k='z'+str(i)
            body=dna(198 if i%2 else 212)
            word=dna(2)
            left,right=dna(2550),dna(2550)
            anchor=left+word
            long=anchor+body+word+right
            short=anchor+right
            start=len(anchor)-1
            end=start+len(body)+2
            targets.append([k,k,start,end])
            truth.append([k,tag,SCENARIOS[tag]])
            print('>'+k,long,sep='\n',file=ref)
            if tag=='duplicate':print('>alt'+k,long,sep='\n',file=ref)
            shift=(rng.choice([-1,1])*rng.randint(25,95) if holdout else 55)
            nshort={'pure_long':0,'pure_short':16,'mixed_12_4':4,'mixed_13_3':3,'two_records':2}.get(tag,8)
            for j in range(16):
                is_short=j<nshort
                sample='B' if tag=='separate' and is_short else 'A'
                q='r'+str(len(metadata))
                name=k+'_'+str(j)
                if tag=='one_molecule' and is_short:name=k+'_same'
                if tag=='foldback':name=k+'_'+str(j%8)
                metadata.append([q,sample,name])
                l,u=rng.randrange(850,2400),rng.randrange(850,2400)
                seq=long
                if is_short:
                    seq=short if tag!='shifted' else long[:start+shift]+long[end+shift:]
                seq=noisy(seq[start-l:len(seq)-len(right)+u])
                if j%2 and not (is_short and tag=='one_strand'):
                    seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
                print('>'+q,seq,sep='\n',file=reads)
    tr.write(d/'targets.tsv',tr.TARGET,targets)
    tr.write(d/'samples.tsv',mx.META,metadata)
    tr.write(d/'truth.tsv',['id','scenario','ideal'],truth)


def live(dest,holdout=False):
    dest.mkdir()
    with TemporaryDirectory(dir=dest) as tmp:
        d=Path(tmp)
        generate(d,holdout)
        for name in ('samples','targets','truth'):
            (d/(name+'.tsv')).replace(dest/(name+'.tsv'))
        mx.build(mx.intervals(dest/'targets.tsv'),d/'reference.fa',dest/'anchors.tsv')
        cmd=['minimap2','-t','2','-x','map-pb','-c','--eqx','-N','10','-p','0.5',d/'reference.fa',d/'reads.fa.gz']
        with subprocess.Popen(cmd,text=True,stdout=subprocess.PIPE) as p:
            with gzip.open(dest/'map.tsv.gz','wt',compresslevel=6) as z:
                print(*tr.ALIGN,sep='\t',file=z)
                for r in tr.paf(p.stdout):print(*(r[x] for x in tr.ALIGN),sep='\t',file=z)
            if p.wait():raise ValueError('mapping failed')
    replay(dest,dest)


def replay(src,dest):
    dest.mkdir(exist_ok=True)
    mx.run(src/'targets.tsv',src/'samples.tsv',src/'anchors.tsv',
           tr.table(src/'map.tsv.gz',tr.ALIGN),dest)
    truth={r['id']:r['scenario'] for r in tr.table(src/'truth.tsv',['id','scenario','ideal'])}
    counts=defaultdict(Counter)
    for r in tr.table(dest/'loci.tsv',mx.LOCUS):
        counts[truth.pop(r['id'])][r['status']]+=1
    states='WITHIN_SAMPLE BETWEEN_SAMPLES LONG_OBSERVED SHORT_OBSERVED REVIEW UNRESOLVED'.split()
    n=sum(counts['pure_long'].values())
    if n not in (N,10) or truth or any(sum(counts[k][t] for t in states)!=n for k in SCENARIOS):
        raise ValueError('incomplete simulation')
    tr.write(dest/'metrics.tsv',['scenario','n','ideal',*states],
             ([k,n,SCENARIOS[k],*[counts[k][t] for t in states]] for k in SCENARIOS))
    print((dest/'metrics.tsv').read_text())


if __name__=='__main__':
    {'live':live,'holdout':lambda path:live(path,True),'replay':replay}[sys.argv[1]](*map(Path,sys.argv[2:]))

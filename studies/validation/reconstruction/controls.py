"""Combined representation and cross-assembly mapping controls."""
from collections import Counter
import csv
from pathlib import Path
import random
import subprocess
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_concordance as cc


def reverse(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def generate(out):
    rng=random.Random(1528073)
    keys,primary,rep,extras,dup = [],[],[],[],[]
    left,right = [],[]
    classes = ['alias']*48
    for label in ('paralog','one_snp','partial','shift','strand','state'):
        classes += [label]*24
    for i,label in enumerate(classes):
        lid=f'T{i:04d}'
        dna=''.join(rng.choices('ACGT',k=12000))
        alt=''.join(rng.choice('ACGT'.replace(b,'')) if rng.random()<0.025 else b for b in dna)
        rev=bool(i%2)
        body=80 if i%4>1 else 0
        if label=='alias':
            extras.append((lid,reverse(dna) if rev else dna))
        elif label=='paralog':
            dup.append(dna)
        elif label=='one_snp':
            extras.append((lid,dna[:-1]+rng.choice('ACGT'.replace(dna[-1],''))))
        elif label=='partial':
            extras.append((lid,dna[500:-500]))
        primary.append(dna)
        rep.append(reverse(alt) if rev else alt)
        x=i*12300+6000
        start=x-(body if rev else 0)+(20 if label=='shift' else 0)
        b=80-body if label=='state' else body
        left.append((lid,'A','chr1',x,x+body,'+','F' if body else 'J'))
        right.append((lid,'B','chr1',start,start+b,'-' if rev!=(label=='strand') else '+','F' if b else 'J'))
        keys.append((lid,label))
    sep='N'*300
    for name,rows in [('A',[('chr1',sep.join(primary)),('chr2',sep.join(dup))]+extras),
                      ('B',[('chr1',sep.join(rep))])]:
        with (out/(name+'.fa')).open('w') as f:
            for k,dna in rows:
                print('>'+k,dna,sep='\n',file=f)
    for name,data in [('A',left),('B',right)]:
        cc.write(out/(name+'.tsv'),' '.join(cc.KEYS),data)
    cc.write(out/'truth.tsv','locus_id label',keys)
    (out/'chromosomes.txt').write_text('chr1\nchr2\n')


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def run(out,archive=None):
    out.mkdir()
    if not archive:
        generate(out)
        subprocess.run([sys.executable,'-B','scripts/tevox_alias.py','--chromosomes',out/'chromosomes.txt',
                        '--fasta',out/'A.fa','--emit-fasta','--output',out/'alias'],check=True)
        assert {r['contig'] for r in read(out/'alias/aliases.tsv')} == {
            r['locus_id'] for r in read(out/'truth.tsv') if r['label']=='alias'}
    src=archive or out
    truth={r['locus_id']:r['label'] for r in read(src/'truth.tsv')}
    results=[]
    for arm,path in [('raw',out/'A.fa'),('canonical',out/'alias/assembly.fa.gz')]:
        args=['--replay',archive/arm] if archive else ['--fasta',f'A={path}','--fasta',f'B={out}/B.fa']
        subprocess.run([sys.executable,'-B','scripts/tevox_concordance.py','--left',f'A={src}/A.tsv',
                        '--right',f'B={src}/B.tsv','--output',out/arm,*args],check=True)
        rows=read(out/arm/'concordance.tsv')
        if len(rows)!=len(truth):
            raise ValueError('lost controls')
        for group,n in sorted(Counter(truth.values()).items()):
            counts=Counter(r['decision'] for r in rows if truth[r['locus_id']]==group)
            results.append((arm,group,n,*(counts[k] for k in ['VERIFY','UNRESOLVED','DISCORDANT','STATE_CONFLICT'])))
    cc.write(out/'scores.tsv','arm group n verified unresolved discordant state_conflict',results)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

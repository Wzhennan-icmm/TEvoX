"""Follow-up transfer of nominated intervals to alternate assemblies and back."""
from pathlib import Path
import csv
import sys
import subprocess
import gzip
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_locate as loc
from tevox_relic import write

ASSEMBLIES={'yakGCA':'GCA_047112585','ereGCA':'GCA_047116545','yakGCF':'GCF_016746365','ereGCF':'GCF_003286155'}
FLY={'yakuba':'droYak2','erecta':'droEre1'}
FLANK=2200


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def extract(file,rows):
    pending=defaultdict(list)
    for r in rows:
        pending[r['contig']].append(r)
    for chrom,seq in loc.fasta_records(file):
        for r in pending.pop(chrom,[]):
            x,y=int(r['start']),int(r['end'])
            dna=seq[x-FLANK:y+FLANK].decode()
            if len(dna)!=2*FLANK+y-x:
                raise ValueError('truncated flank')
            yield r,dna
        if not pending:
            break
    if pending:
        raise ValueError(pending.keys())


def align(query,genome,paf):
    cmd=['minimap2','-cx','asm10','-t1','--eqx','-p0.4','-N20',str(genome),str(query)]
    with gzip.open(paf,'wb') as out,subprocess.Popen(cmd,stdout=subprocess.PIPE) as p:
        for line in p.stdout:
            out.write(line)
        if p.wait():
            raise RuntimeError('alignment failed')


def forward(fly,refs,out):
    out.mkdir()
    rows=read(Path(__file__).with_name('focus.tsv'))
    with (out/'long.fa').open('w') as f:
        for g,k in FLY.items():
            for r,dna in extract(fly/(k+'.fa'),[r for r in rows if r['sample']==g]):
                print('>'+r['locus_id']+'.'+g,dna,sep='\n',file=f)
    for name,stem in ASSEMBLIES.items():
        align(out/'long.fa',next(refs.glob(stem+'*.fna.gz')),out/(name+'.paf.gz'))


def score_hits(paf,sizes):
    hits=defaultdict(list)
    with gzip.open(paf,'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            q=row[0]
            m=sizes[q]
            h=loc.trace(row,m,m,FLANK)
            if h:
                hits[q].append(h)
    for q in sizes:
        group=hits[q]
        if len(group)!=1:
            continue
        h=group[0]
        if h['primary'] and 40<=h['mapq']<255 and h['state']=='F':
            yield q,h


def calls(folder):
    sizes={r['locus_id']+'.'+r['sample']:int(r['end'])-int(r['start'])
           for r in read(Path(__file__).with_name('focus.tsv'))}
    for assembly in ASSEMBLIES:
        for q,h in score_hits(folder/(assembly+'.paf.gz'),sizes):
            yield dict(query=q,sample=assembly,**h)


def back(fly,refs,d):
    first=list(calls(d))
    with (d/'back.fa').open('w') as f:
        for name,stem in ASSEMBLIES.items():
            for r,dna in extract(next(refs.glob(stem+'*.fna.gz')),[r for r in first if r['sample']==name]):
                if not set(dna)-set('ACGT'):
                    print('>'+r['query']+'.'+name,dna,sep='\n',file=f)
    for g,k in FLY.items():
        align(d/'back.fa',fly/(k+'.fa'),d/(g+'.paf.gz'))


def score(data,out):
    out.mkdir(exist_ok=True)
    first=list(calls(data))
    raw=read(Path(__file__).with_name('focus.tsv'))
    sizes={r['query']+'.'+r['sample']:r['end']-r['start'] for r in first}
    ret={g:dict(score_hits(data/(g+'.paf.gz'),sizes)) for g in FLY}
    rows=[]
    for r in first:
        q=r['query']
        k,g=q.split('.')
        a=next(x for x in raw if x['sample']==g and x['locus_id']==k)
        b=ret[g].get(q+'.'+r['sample'])
        verified=bool(b and a['contig']==b['contig'] and b['strand']==r['strand'] and
                      all(abs(int(a[x])-b[x])<=5 for x in ('start','end')))
        rows.append((k,g,r['sample'],r['contig'],r['start'],r['end'],r['strand'],r['mapq'],
                     r['body_matches'],r['body_paired'],'RETURN' if verified else 'CHECK'))
    write(out/'transfer.tsv','locus_id source assembly contig start end strand mapq exact paired reciprocal'.split(),rows)


if __name__=='__main__':
    {'forward':forward,'back':back,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

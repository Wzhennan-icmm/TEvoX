"""Trace masked and native probes through a near relative and back."""
import csv
from collections import defaultdict
from pathlib import Path
import subprocess, sys, gzip
from statistics import median_low

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import write
from tevox_locate import fasta_records, steps, trace

REL = {'santomea':'yakuba','teissieri':'yakuba','orena':'erecta'}
PARENT = {'yakuba':'GCA_047112585','erecta':'GCA_047116545'}
FLANK = 1200
HEAD = ('locus_id source mode sample contig strand mapq primary left right '
        'left_matches right_matches agreement_left agreement_right exact paired native').split()
FROZEN = ('locus_id source contig start end strand status groups_J tier').split()


def read(f):
    with (gzip.open(f,'rt') if f.suffix=='.gz' else f.open()) as x:
        yield from csv.DictReader(x,delimiter='\t')


def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


def genome(root,name):
    if name in PARENT:
        return next((root/'a9/genomes').glob(PARENT[name]+'*.fa'))
    if name in ('dm6','droSim1','droSec1','droAna2'):
        return root/'fly'/(name+'.fa')
    if name in ('rhopaloa','kikkawai','elegans'):
        return root/'a15/genomes'/('elegans2.fa.gz' if name=='elegans' else name+'.fa.gz')
    return root/'a9/polarity'/(name+'.fa.gz')


def extract(path,requests):
    index = defaultdict(list)
    seqs = {}
    for k,(c,a,b,z) in requests.items():
        index[c].append((k,a,b,z))
    for c,dna in fasta_records(path):
        for k,a,b,z in index.pop(c,[]):
            if 0<=a<=b<=len(dna):
                s = dna[a:b].decode()
                if not set(s)-set('ACGT'):
                    seqs[k] = s if z=='+' else rc(s)
        if not index:
            break
    if index:
        raise ValueError('unknown contigs')
    return seqs


def run(root,out):
    out.mkdir(exist_ok=True)
    rows,queries = [],[]
    bodies = {(r['locus_id'],r['sample']):r['body']
              for r in read(root/'a17/genome/alleles.tsv') if r['sample'] in PARENT}
    for g in PARENT:
        wants = {}
        for r in read(root/'a17/TEvoX-validation/ledger.tsv'):
            if r['veto']!='.' or r['groups_J']=='.':
                continue
            k = r['locus_id']
            c,a,b,z = [r[g+'_'+col] for col in ('contig','start','end','strand')]
            rows.append((k,g,c,a,b,z,r['status'],r['groups_J'],r['tier']))
            wants[k] = (c,int(a)-FLANK,int(b)+FLANK,z)
        seqs = extract(genome(root,g),wants)
        if len(seqs)!=22:
            raise ValueError('incomplete focal windows')
        for k,s in seqs.items():
            if bodies[k,g]!=s[FLANK:-FLANK]:
                raise ValueError(f'genome and oriented carrier disagree for {k} {g}')
            queries.extend([('F',k,g,s),('J',k,g,s[:FLANK]+s[-FLANK:])])
    write(out/'focal.tsv',FROZEN,rows)
    for name in REL:
        align(genome(root,name),queries,out/(name+'.paf.gz'))


def align(target,probes,path):
    cmd = ['minimap2','-cx','asm20','-k12','-w6','-t1','--eqx','-p0.4','-N20',target,'-']
    fa = ''.join(f'>{k}.{g}.{mode}\n{s}\n' for mode,k,g,s in probes)
    paf = subprocess.check_output(cmd,input=fa,text=True)
    with gzip.open(path,'wt') as f:
        for line in paf.splitlines():
            r = line.split('\t')
            keep = r[:12]+[x for x in r[12:] if x.startswith(('cg:Z:','tp:A:'))]
            f.write('\t'.join(keep)+'\n')


def anchor_data(row,width):
    n,q0,q1,t,end = [int(row[i]) for i in (1,2,3,7,8)]
    if n!=2*FLANK+width:
        raise ValueError('query length')
    first,last = (q0,q1) if row[4]=='+' else (n-q1,n-q0)
    bounds = FLANK,FLANK+width
    offsets = [[],[]]
    cig,= [x[5:] for x in row[12:] if x.startswith('cg:Z:')]
    for q,nxt,target,op,_ in steps(cig,first,last,t,end):
        if op!='=':
            continue
        for j,(lo,hi) in enumerate(((bounds[0]-120,bounds[0]-40),(bounds[1]+40,bounds[1]+120))):
            length = max(0,min(hi,nxt)-max(lo,q))
            offsets[j].extend([target-q+bounds[j]]*length)
    if min(map(len,offsets))<52:
        return None
    endpoints = [median_low(a) for a in offsets]
    fractions = [sum(abs(v-x)<=4 for v in a)/len(a) for x,a in zip(endpoints,offsets)]
    return [*endpoints,*map(len,offsets),*fractions]


def hits(path,sample,lengths):
    with gzip.open(path,'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            k,g,m = row[0].split('.')
            size = lengths[k,g]
            width = size if m=='F' else 0
            flank = anchor_data(row,width)
            if flank is None:
                continue
            native = trace(row,width,size,FLANK)
            core = [native[x] for x in ('body_matches','body_paired','state')] if native else [0,0,'?']
            yield [k,g,m,sample,row[5],row[4],row[11],int('tp:A:P' in row),*flank,*core]


def resolve(items,zero=False):
    if not items:
        return 'NO_SPAN',None
    modes = ['J'] if zero else ['F','J']
    if sorted(r[2] for r in items)!=modes:
        return 'PARTIAL_OR_MULTI',None
    ordered = sorted(items,key=lambda x:x[2])
    f,j = ordered[0],ordered[-1]
    if any(r[7]!=1 or not 40<=int(r[6])<255 or min(r[12:14])<.80 for r in items):
        return 'WEAK',None
    if f[4:6]!=j[4:6] or max(abs(f[i]-j[i]) for i in (8,9))>5:
        return 'DISCORDANT',None
    return 'PLACED',f


def forwards(src,out):
    lengths = {(r['locus_id'],r['source']):int(r['end'])-int(r['start']) for r in read(src/'focal.tsv')}
    index = defaultdict(list)
    for t in REL:
        for h in hits(src/(t+'.paf.gz'),t,lengths):
            index[h[0],h[1],t].append(h)
    write(out/'hits.tsv',HEAD,(r for rows in index.values() for r in rows))
    return {(k,g,t):resolve(index[k,g,t]) for k,g in lengths for t in REL}


def reverse(root,src):
    placements = forwards(src,src)
    probes = defaultdict(list)
    for t,g in REL.items():
        wants = {}
        for (k,s,u),(code,h) in placements.items():
            if g==s and t==u and h and 0<=h[9]-h[8]<=500:
                wants[k] = (h[4],h[8]-FLANK,h[9]+FLANK,h[5])
        for k,seq in extract(genome(root,t),wants).items():
            if len(seq)>2*FLANK:
                probes[g].append(('F',k,t,seq))
            probes[g].append(('J',k,t,seq[:FLANK]+seq[-FLANK:]))
    for g,data in probes.items():
        align(genome(root,g),data,src/(g+'.rev.gz'))


if __name__=='__main__':
    root,dest=map(Path,sys.argv[1:])
    run(root,dest)
    reverse(root,dest)

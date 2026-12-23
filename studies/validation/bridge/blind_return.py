"""Extend the C and long-decoy simulations for a paired outer-flank return test."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import hashlib
from pathlib import Path
from random import Random

from blind_generate import RC, W, forward, write
from blind_score import load
from blind_stress import fasta


TARGETS = ('positive','decoy','one_side')
ORIGIN = 4200+200+W


def emit(f,key,left,inner,right,rng):
    spacer = lambda: ''.join(rng.choices('ACGT',k=200))
    f.write(f'>{key}\n'+left+spacer()+inner+spacer()+right+'\n')


def make(panel,decoy,out,model):
    rng = Random(3284907)
    data = load(panel/'truth.tsv','locus_id valid contig start end strand')
    windows = load(decoy/'windows.tsv','locus_id contig')
    if len(windows)!=256 or windows.keys()!={k for k,t in data.items() if int(t['valid'])}:
        raise ValueError('expected C paired window data')
    original = fasta(panel/'direct.fa')
    genome = fasta(panel/'genome.fa')
    displaced = fasta(decoy/'genome.fa')
    calls = [load(d/model/'calls.tsv','locus_id genome_id contig start end strand state sources')
             for d in (panel,decoy)]
    if calls[0].keys()-data.keys() or calls[1].keys()-windows.keys():
        raise ValueError('calls outside parent panels')
    queries,templates = [],[]
    header = 'locus_id genome_id contig start end strand state sources strong mask'
    out.mkdir(parents=True)
    with ExitStack() as stack:
        files = {g:stack.enter_context((out/(g+'.fa')).open('x')) for g in (*'ABCD',*TARGETS)}
        def bases():
            return ''.join(rng.choices('ACGT',k=4200))
        for k,win in sorted(windows.items()):
            t = data[k]
            start,end = int(t['start']),int(t['end'])
            root = (bases(),bases())
            for g in 'ABCD':
                seq = original[k+'.'+g]
                p = rng.uniform(.021,.065)
                u,v = [forward(rng,s,p,True) for s in root]
                emit(files[g],k,u,seq,v,rng)
                templates.append((k,g,k,ORIGIN,ORIGIN+len(seq)-2*W,'+','.'))
            u,v = [forward(rng,s,int(t['rate'])/100,True) for s in root]
            if t['strand']=='-':
                u,v = v.translate(RC)[::-1],u.translate(RC)[::-1]
            half = (u,bases()) if rng.random()<.5 else (bases(),v)
            for name,(left,right) in zip(TARGETS,[(u,v),(bases(),bases()),half]):
                positive = name=='positive'
                contig = t['contig'] if positive else win['contig']
                dna = (genome if positive else displaced)[contig]
                inner = dna[start-W:end+W]
                if len(inner)!=end-start+2*W:
                    raise ValueError('short target window')
                emit(files[name],k,left,inner,right,rng)
                c = calls[0 if positive else 1].get(k)
                if c is not None:
                    if c['contig']!=contig:
                        raise ValueError('unexpected target')
                    r = dict(c,genome_id=name,contig=k)
                    for field in ('start','end'):
                        r[field] = ORIGIN+int(c[field])-start
                    queries.append([r[x] for x in header.split()])
    write(out/'templates.tsv','locus_id genome_id contig start end strand mask',templates)
    write(out/'calls.tsv',header,queries)
    inputs = sorted(out.iterdir())
    with (out/'inputs.sha256').open('x') as f:
        for p in inputs:
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)


def score(folder):
    with (folder/'loci.tsv').open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    metrics = []
    for g in TARGETS:
        data = [r for r in rows if r['genome_id']==g]
        results = Counter(r['result'] for r in data)
        states = Counter(r['state'] for r in data if r['result']=='SUPPORTED')
        metrics.append([g,256,len(data),results['CONFLICT'],results['UNRESOLVED'],
                        results['SUPPORTED'],states['J'],states['F']])
    write(folder/'performance.tsv','arm total forward conflict unresolved supported kept_J kept_F',metrics)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_subparsers(dest='action',required=True)
    create = cmd.add_parser('make')
    for name in ('panel','decoy','out'):
        create.add_argument(name,type=Path)
    create.add_argument('--model',choices=['new','base'],default='new')
    cmd.add_parser('score').add_argument('folder',type=Path)
    args = p.parse_args()
    if args.action=='make':
        make(args.panel,args.decoy,args.out,args.model)
    else:
        score(args.folder)

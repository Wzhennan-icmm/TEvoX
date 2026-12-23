"""Post-freeze long-window decoys derived from the callable C subset."""
import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path
from random import Random
import shutil

from blind_generate import write
from blind_score import load


def fasta(path):
    # Specific to single-line records from blind_generate.py.
    with path.open() as stream:
        return {line.strip()[1:]:next(stream).strip() for line in stream}


def make(panel,out):
    metadata = load(panel/'truth.tsv','locus_id contig valid start end')
    loci = {k:r for k,r in metadata.items() if r['valid']=='1'}
    if len(loci)!=256 or not any(r['rate']=='32' for r in loci.values()):
        raise ValueError('expected the complete C panel')
    out.mkdir(parents=True)
    rng = Random(309581)
    targets = fasta(panel/'genome.fa')
    windows = []
    records = []
    for k,row in sorted(loci.items()):
        seq = targets[row['contig']]
        a,b = int(row['start']),int(row['end'])
        left,right = rng.randint(700,1150),rng.randint(700,1150)
        if a<left or len(seq)-b<right:
            raise ValueError('truncated input')
        # Fresh context independently replaces each end of the homologous interval.
        prefix = ''.join(rng.choices('ACGT',k=a-left))
        suffix = ''.join(rng.choices('ACGT',k=len(seq)-b-right))
        name = f'd{rng.getrandbits(63):016x}'
        records.append((name,prefix+seq[a-left:b+right]+suffix))
        windows.append((k,name,left,right,int(left>=900)+int(right>=900)))
    rng.shuffle(records)
    with (out/'genome.fa').open('x') as f:
        for name,dna in records:
            f.write(f'>{name}\n{dna}\n')
    write(out/'windows.tsv','locus_id contig left right reaches',windows)
    for tag in ('direct','bridge'):
        with (out/(tag+'.fa')).open('x') as f:
            for name,dna in fasta(panel/(tag+'.fa')).items():
                if name.split('.')[0] in loci:
                    f.write(f'>{name}\n{dna}\n')
    shutil.copyfile(panel/'groups.tsv',out/'groups.tsv')
    for file in ('templates.tsv','bridges.tsv'):
        with (panel/file).open() as f:
            rows = csv.reader(f,delimiter='\t')
            write(out/file,' '.join(next(rows)),(r for r in rows if r[0] in loci))
    inputs = sorted(out.iterdir())
    with (out/'inputs.sha256').open('x') as f:
        for p in inputs:
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)


def score(folder,out):
    windows = load(folder/'windows.tsv','locus_id reaches')
    if len(windows)!=256:
        raise ValueError('expected 256 decoys')
    rows = []
    for model in ('base','direct','bridge_only','new'):
        calls = load(out/model/'calls.tsv','locus_id state')
        if calls.keys()-windows.keys():
            raise ValueError('unknown stress locus')
        for size in ('all','0','1','2'):
            ids = [k for k,w in windows.items() if size=='all' or size==w['reaches']]
            counts = Counter(calls[k]['state'] for k in ids if k in calls)
            rows.append((model,size,len(ids),sum(counts.values()),counts['J'],counts['F']))
    write(out/'stress.tsv','method reaching_flanks decoys accepted false_J false_F',rows)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['make','score'])
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    args = p.parse_args()
    (make if args.action=='make' else score)(args.folder,args.out)

"""Exploratory screen for additional bilateral insertions in the two 2025 annotations."""
import argparse
from collections import Counter,defaultdict
import csv
from pathlib import Path
import re
import subprocess

from library_gebert import ELEMENT, alignments, fasta

CARRIERS = {'Dyak': ('GCA_047112585', 'yakuba'), 'Dere': ('GCA_047116545', 'erecta')}
OPT = '-x asm20 -k13 -w5 -s50 -m40 -N10 -p0.5 -c --eqx -t2'.split()
SIZE = 600


def emit(f, fields, rows):
    with f.open('x',newline='') as stream:
        w = csv.writer(stream,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)


def candidates(args, genome, sample):
    species = CARRIERS[sample][1]
    data, ids = fasta(genome), {}
    with genome.open() as f:
        for line in f:
            if line.startswith('>') and ' chromosome ' in line:
                ids[ELEMENT[line.split(' chromosome ')[1].split(',')[0]]] = line[1:].split()[0]
    calls = defaultdict(list)
    path = args.annotation/('D.'+species+'.hic_scaffolds_final.fa.out.gz')
    for c,a,b,n,tag,cls in alignments(path):
        if c in ids:
            if n!=len(data[ids[c]]):
                raise ValueError('inconsistent release')
            calls[ids[c]].append((a,b,tag,cls))
    counts = Counter()
    items = {}
    with (args.output/(sample+'.fa')).open('xb') as f:
        for c,track in sorted(calls.items()):
            track.sort()
            prev = 0
            for i,(a,b,tag,cls) in enumerate(track):
                left = max(prev,a-SIZE)
                prev = max(prev,b)
                right = min(track[i+1][0] if i+1<len(track) else len(data[c]),b+SIZE)
                counts['chromosomal'] += 1
                if (not 80<=b-a<=10000 or cls.split('/')[0] not in ['LINE','LTR','DNA','RC','SINE']):
                    continue
                counts['class_length'] += 1
                if min(a-left,right-b)<200 or re.search(b'[^ACGT]',data[c][left:right]):
                    continue
                counts['isolated'] += 1
                name = sample+str(len(items))
                items[name] = c,a,b,tag,cls
                for side,seq in [('L',data[c][left:a]),('R',data[c][b:right])]:
                    f.write(('>'+name+side+'\n').encode()+seq+b'\n')
    emit(args.output/(sample+'.tsv'),'id contig start end label class',([key,*v] for key,v in items.items()))
    print(sample,counts,flush=True)
    return items


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['genomes','annotation','output']:
        p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    d=args.output
    d.mkdir(parents=True)
    files={s:next(args.genomes.glob(key+'.*.fa')) for s,(key,_) in CARRIERS.items()}
    for name in CARRIERS:
        candidates(args,files[name],name)
    for source,target in [('Dere','Dyak'),('Dyak','Dere')]:
        with (d/(source+'.paf')).open('xb') as f:
            subprocess.run(['minimap2',*OPT,str(files[target]),str(d/(source+'.fa'))],stdout=f,check=True)


if __name__=='__main__':
    main()

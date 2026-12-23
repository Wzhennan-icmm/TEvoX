"""Gather full and hypothetical joined configurations for retained TE loci."""
import argparse
import csv
import gzip
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]/'scripts'), str(HERE.parent/'references')]
from polarity import read_fasta, digest
from tevox_direct import INSET, SPAN, WINDOW

INGROUP = ('dm6','droEre1','droSec1','droSim1','droYak2')
TARGETS = ('droAna2','eugracilis','takahashii','ficusphila','suzukii','biarmipes','elegans')
OPTIONS = '-x asm20 -k13 -w7 -m35 -n3 -s40 -p0.5 -N10 -c --eqx'.split()


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def coordinates(row):
    positions = {}
    for entry in row['positions'].split(','):
        name, span = entry.split('/',1)
        chrom, position = span.rsplit(':',1)
        a,b = map(int,position.split('-'))
        if name in positions or row[name] not in {'0','1'} or a < 0 or b < a:
            raise ValueError(f'invalid or duplicate position {entry}')
        positions[name] = chrom,a,b
    return positions


def retained(folder):
    table = records(folder/'filtered.tsv')
    data = {r['locus_id']:r for r in records(folder/'evidence.tsv')}
    if len(table) != 49 or len({r['locus_id'] for r in table}) != 49:
        raise ValueError('expected 49 retained alpha.10 combined TE loci')
    for r in table:
        source = data[r['locus_id']]
        if any(source[g]!=r[g] for g in ['droAna2',*INGROUP]):
            raise ValueError('state mismatch')
        if any(s in source['families'].upper() for s in ('DNAREP1','TART_DV')):
            raise ValueError('excluded family retained')
        yield source


def extract(fly, dual, folder):
    evidence = list(retained(dual))
    with (folder/'templates.tsv').open('x') as meta, (folder/'templates.fa').open('xb') as f:
        print('locus_id','source','annotated','contig','start','end','near','distal',sep='\t',file=meta)
        for g in INGROUP:
            seqs = read_fasta(fly/(g+'.fa'))
            for row in evidence:
                if row[g] != '1':
                    continue
                locus = row['locus_id']
                chrom,a,b = coordinates(row)[g]
                dna = seqs[chrom]
                annotated = any(v.split('/')[0] == g for v in row['original_members'].split(','))
                if not (0 <= a < b <= len(dna)):
                    raise ValueError(f'invalid template {locus} {g}')
                near = a >= WINDOW and b+WINDOW <= len(dna)
                distal = a >= INSET+SPAN and b+INSET+SPAN <= len(dna)
                print(locus,g,int(annotated),chrom,a,b,int(near),int(distal),sep='\t',file=meta)
                if not near:
                    continue
                parts = {'full':dna[a-WINDOW:b+WINDOW],
                         'join':dna[a-WINDOW:a]+dna[b:b+WINDOW]}
                if distal:
                    parts.update(L=dna[a-INSET-SPAN:a-INSET], R=dna[b+INSET:b+INSET+SPAN])
                for mode, seg in parts.items():
                    f.write(f'>{locus}.{g}.{mode}\n'.encode()+seg+b'\n')
            del seqs


def ref(g, fly, outer):
    return fly/(g+'.fa') if g=='droAna2' else outer/(g+'.fa.gz')


def run(args):
    args.output.mkdir(parents=True)
    extract(args.fly, args.dual, args.output)
    inputs = [args.dual/'filtered.tsv',args.dual/'evidence.tsv',
              *(args.fly/(g+'.fa') for g in INGROUP), args.output/'templates.fa']
    with (args.output/'inputs.tsv').open('x') as f:
        print('name','sha256',sep='\t',file=f)
        for path in inputs:
            print(path.name,digest(path),sep='\t',file=f)
        for g in TARGETS:
            target = ref(g,args.fly,args.outer)
            print(target.name,digest(target),sep='\t',file=f,flush=True)
            print('Align',g,flush=True)
            cmd = ['minimap2',*OPTIONS,'-t',str(args.threads),str(target),str(args.output/'templates.fa')]
            with (args.output/(g+'.log')).open('x') as log:
                raw = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=log,check=True).stdout
            (args.output/(g+'.paf.gz')).write_bytes(gzip.compress(raw,mtime=0))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('fly','outer','dual','output'):
        parser.add_argument('--'+arg,required=True,type=Path)
    parser.add_argument('--threads', type=int, default=2)
    run(parser.parse_args())

"""Fetch fixed NCBI files, check hashes and summarize assembly continuity."""
import argparse
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import re
import shutil
import subprocess

from library import fasta


def n50(lengths):
    total = sum(lengths)
    partial = 0
    for n in sorted(lengths, reverse=True):
        partial += n
        if 2*partial >= total:
            return n


def measure(path):
    data = fasta(path)
    sizes = [len(seq) for seq in data.values()]
    runs = [len(m[0]) for seq in data.values() for m in re.finditer(b'[ACGT]+',seq)]
    return [sum(sizes), len(sizes), n50(sizes), sum(sizes)-sum(runs), n50(runs)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fly',type=Path,required=True)
    p.add_argument('--genomes',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    args.genomes.mkdir(parents=True,exist_ok=True)
    items = [(sp,name,args.fly/(name+'.fa')) for sp,name in
             [('Drosophila erecta','droEre1'),('Drosophila yakuba','droYak2')]]
    with Path(__file__).with_suffix('.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            path=args.genomes/r['filename']
            if not path.exists() and args.download:
                subprocess.run(['curl','-fsSL','--retry','2',r['url'],'-o',str(path)],check=True)
            if sha256(path.read_bytes()).hexdigest()!=r['sha256']:
                raise ValueError(f'checksum mismatch for {path}')
            if path.name.endswith('.fna.gz'):
                fa=path.with_suffix('').with_suffix('.fa')
                if fa.exists():
                    with gzip.open(path,'rb') as inp,fa.open('rb') as out:
                        while True:
                            chunk=inp.read(1<<20)
                            if out.read(1<<20)!=chunk:
                                raise ValueError(f'wrong decompressed FASTA {fa}')
                            if not chunk:
                                break
                else:
                    with gzip.open(path,'rb') as inp,fa.open('xb') as out:
                        shutil.copyfileobj(inp,out)
                items.append((r['species'],r['accession'],fa))
    with args.output.open('x') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        w(['species','assembly','bp','records','record_N50','non_ACGT','ACGT_run_N50'])
        for sp,name,path in items:
            w([sp,name,*measure(path)])


if __name__=='__main__':
    main()

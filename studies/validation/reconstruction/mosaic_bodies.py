"""Recreate the legacy annotation library from the six merged alpha.7 BEDs."""
import csv
from pathlib import Path
import sys
from mosaic_report import read
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_denovo import fasta


def historical(fly,merged,out):
    out.mkdir()
    with (out/'bodies.fa').open('wb') as f, (out/'bodies.tsv').open('w') as fields:
        for r in read(merged/'genomes.tsv'):
            g = r['genome_id']
            dna = fasta(fly/(g+'.fa'))
            with (merged/r['te_annotation']).open() as bed:
                for c,a,b,name,_,_,family,t in csv.reader(bed,delimiter='\t'):
                    seq = dna[c][int(a):int(b)]
                    if len(seq)>=60 and b'N' not in seq:
                        f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
                        print(name,g,c,int(a),int(b),family.upper(),t,sep='\t',file=fields)
            del dna


if __name__=='__main__':
    historical(*map(Path,sys.argv[1:]))

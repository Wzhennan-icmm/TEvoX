"""Build the same historical dual-exclusion controls as alpha.12."""
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
from te_family import seqs,exclusion_key

fly,merged=map(Path,sys.argv[1:3])
records = []
for g in ('dm6','droAna2','droEre1','droSec1','droSim1','droYak2'):
    dna=seqs(fly/(g+'.fa'))
    with (merged/(g+'.bed')).open() as bed:
        for c,a,b,mid,_,_,fam,_ in csv.reader(bed,delimiter='\t'):
            if exclusion_key(fam) in ('DNAREP1_DM','TART_DV'):
                records.append((mid,g,c,a,b,exclusion_key(fam)))
                sys.stdout.buffer.write(f'>{mid}\n'.encode()+dna[c][int(a):int(b)]+b'\n')
    del dna

if len(sys.argv) == 4:
    with Path(sys.argv[3]).open('x', newline='') as f:
        table = csv.writer(f, delimiter='\t', lineterminator='\n')
        table.writerow('reference genome_id contig start end label'.split())
        table.writerows(records)

"""Read the six verified Muller elements for both Gebert chromosome assemblies."""
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'references'))
from library_gebert import alignments

folder=Path(sys.argv[1])
with Path(sys.argv[2]).open() as f:
    chrom = {(r['species'],r['element']):(r['contig'],int(r['assembly']))
             for r in csv.DictReader(f,delimiter='\t')}
for s in ['yakuba','erecta']:
    for c,a,b,n,name,family in alignments(folder/('D.'+s+'.hic_scaffolds_final.fa.out.gz')):
        if (s,c) in chrom:
            contig,length=chrom[s,c]
            if length!=n or not 0<=a<b<=length:
                raise ValueError('unexpected assembly')
            print(s,contig,a,b,name+'#'+family,sep='\t')

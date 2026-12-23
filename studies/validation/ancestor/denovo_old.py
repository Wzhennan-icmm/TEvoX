"""Regenerate the historical 134 probes and host coordinates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'references'))
from prepare import candidates
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_orthology import sequences

root, out = map(Path,sys.argv[1:])
out.mkdir()
with (out/'pairs.tsv').open('x') as pairs, (out/'positions.tsv').open('x') as positions, (out/'bodies.fa').open('xb') as fa:
    print('locus_id','left_id','right_id',sep='\t',file=pairs)
    print('locus_id','genome_id','contig','start','end','strand',sep='\t',file=positions)
    genomes = [sequences(root/(genome+'.fa')) for genome in ('droYak2','droEre1')]
    for locus, r in candidates().items():
        print(locus, locus+'.Dyak.droYak2', locus+'.Dere.droEre1',sep='\t',file=pairs)
        for (key,genome), dna in zip([('yak','droYak2'),('ere','droEre1')], genomes):
            c, a, b = [r[key+'_'+tag] for tag in ('contig','start','end')]
            print(locus,genome,c,a,b,'+',sep='\t',file=positions)
            fa.write(f'>{locus}.D{key}.{genome}\n'.encode()+dna[c][int(a):int(b)]+b'\n')

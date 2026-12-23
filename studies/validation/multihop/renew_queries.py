"""Extract full and empty-junction queries for all chromosome scan leads."""
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bridge'))
from te_map import seqs

d, genomes = map(Path,sys.argv[1:])
with (d/'both.tsv').open() as f:
    rows = list(csv.DictReader(f,delimiter='\t'))
with (d/'pairs.tsv').open('w') as f:
    print('locus_id','left_id','right_id',sep='\t',file=f)
    for i,r in enumerate(rows,1):
        r['id']=f'R{i:06d}'
    rows.append(dict(species='yakuba',contig='CM105144.1',start=29195926,end=29197233,
                     other='CM120428.1',x=2230721,y=2232036,sense='-',id='TEL122331'))
    for r in rows:
        k=r['id']
        print(k,k+'.yakuba',k+'.erecta',sep='\t',file=f)
comp=bytes.maketrans(b'ACGTN',b'TGCAN')
with (d/'joined.fa').open('wb') as j, (d/'bodies.fa').open('wb') as b, (d/'full.fa').open('wb') as u:
    for g,acc in [('yakuba','GCA_047112585'),('erecta','GCA_047116545')]:
        dna=seqs(next(genomes.glob(acc+'*.fa')))
        for r in rows:
            keys=('contig','start','end') if g==r['species'] else ('other','x','y')
            c,x,y=[r[k] for k in keys]
            x,y=int(x),int(y)
            seq=dna[c]
            if not 1000<=x<y<=len(seq)-1000:
                raise ValueError('boundary outside query')
            full=bytes(seq[x-1000:y+1000])
            if g=='erecta' and r['sense']=='-':
                full=full.translate(comp)[::-1]
            name=f">{r['id']}.{g}\n".encode()
            b.write(name+full[1000:-1000]+b'\n')
            j.write(name+full[:1000]+full[-1000:]+b'\n')
            u.write(name+full+b'\n')
        del dna

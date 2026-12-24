"""Measure context matches against all references and the veto set independently."""
import gzip
from pathlib import Path
import sys
import subprocess
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_ultrashort import fasta
from seed_group import write

FIELDS='copy reference start end matches columns extended veto'.split()


def measure(lib,out):
    denied=set((lib/'exclude.txt').read_text().splitlines())
    with TemporaryDirectory(dir=out) as tmp:
        veto=Path(tmp)/'veto.fa'
        with veto.open('w') as f:
            for k,seq in fasta(lib/'library.fa'):
                if k in denied:print('>'+k,seq,sep='\n',file=f)
        hits={}
        for ref in [veto,lib/'library.fa']:
            cmd=['minimap2','-x','asm20','-k','9','-w','4','-t','1','-c','-m','25',
                 '-s','30','-n','3','-N','10','-p','0.5',ref,out/'contexts.fa']
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as p:
                for line in p.stdout:
                    q,n,a,b,_,name,_,_,_,m,cols,*_=line.split('\t')
                    n,a,b,m,cols=map(int,(n,a,b,m,cols))
                    overlap=min(b,n-120)-max(a,120)
                    if overlap<30 or m*4<3*cols:continue
                    blocked=int(name in denied)
                    wide=int(max(120-a,b-(n-120))>=20)
                    h=(q,blocked,wide)
                    item=(overlap,m,cols,name,a,b)
                    if h not in hits or item>hits[h]:hits[h]=item
                if p.wait():raise RuntimeError('minimap2 failed')
        write(out/'bundle/library.tsv.gz',FIELDS,
              ([q,name,a,b,m,cols,wide,blocked] for (q,blocked,wide),(_,m,cols,name,a,b) in sorted(hits.items())))
        print('context matches',len(hits))


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))

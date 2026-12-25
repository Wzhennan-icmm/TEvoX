"""Verify complete raw Illumina base columns against their SRA archive digests."""
from pathlib import Path
import os,sys,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
from sra_columns import directory


def verify(fd,d):
    fields={k:(a,n) for k,a,n in directory(os.pread(fd,1<<20,0))}
    rows=[]
    for key in ('READ','ALTREAD'):
        name='tbl/SEQUENCE/col/'+key
        a,n=fields[name+'/md5']
        expected=next(x.split()[0] for x in os.pread(fd,n,a).decode().splitlines() if x.endswith('data'))
        a,n=fields[name+'/data']
        h=hashlib.md5()
        for i in range(0,n,1<<22):
            h.update(os.pread(fd,min(n-i,1<<22),a+i))
        if h.hexdigest()!=expected:
            raise ValueError('Archive MD5 mismatch')
        rows.append([key,str(n),expected])
    with (d/'storage.tsv').open('w') as f:
        print('column\tbytes\tmd5',file=f)
        for r in rows:print(*r,sep='\t',file=f)


if __name__=='__main__':
    with Path(sys.argv[1]).open('rb') as f:verify(f.fileno(),Path(sys.argv[2]))

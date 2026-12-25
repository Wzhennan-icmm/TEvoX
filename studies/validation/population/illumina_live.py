"""In-memory SRR12340897 column projection, host prefilter, and junction checks."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import shutil
import hashlib
import os
import subprocess
import sys
import time
from tempfile import TemporaryDirectory
from illumina_integrity import verify
from illumina_score import measure,calls
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
from sra_columns import directory

RUN='SRR12340897'
URL='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+RUN+'/'+RUN
SIZE=3228494755
N=29514572
B=8<<20


def acquire(out,resume_fd=None):
    fd=os.memfd_create('reads.sra') if resume_fd is None else resume_fd
    os.ftruncate(fd,SIZE)
    checks={}
    if resume_fd is not None:
        for line in (out/'chunks.tsv').read_text().splitlines()[1:]:
            label,x,n,h=line.split('\t')
            if hashlib.sha256(os.pread(fd,int(n),int(x))).hexdigest()!=h:
                raise ValueError('incomplete retained range')
            checks[int(x)//B]=h
    def get(i):
        if i in checks:return True
        a=i*B
        b=min(SIZE,a+B)-1
        for t in range(2):
            r=subprocess.run(['curl','-sfS','-m','18','-D','-','--range',f'{a}-{b}',URL],capture_output=True)
            if not r.returncode:
                head,data=r.stdout[:a-b-1].lower(),r.stdout[a-b-1:]
                if b' 206 ' in head and f'content-range: bytes {a}-{b}/{SIZE}\r\n'.encode() in head:
                    if os.pwrite(fd,data,a)!=len(data):raise ValueError('incomplete block')
                    checks[i]=hashlib.sha256(data).hexdigest()
                    if len(checks)%20==0:print('verified',len(checks),flush=True)
                    return True
            time.sleep(2**t)
        print('missing',i,flush=True)
        return False
    if not get(0):raise ValueError('no metadata')
    entries=directory(os.pread(fd,B,0))
    chunks=set()
    for k,a,n in entries:
        if k.endswith('/QUALITY/data'):continue
        if n:chunks.update(range(a//B,(a+n-1)//B+1))
    with ThreadPoolExecutor(max_workers=7) as pool:
        todo=sorted(chunks-checks.keys())
        print('needed',len(todo),flush=True)
        end=time.monotonic()+600
        while todo and time.monotonic()<end:
            for a in range(0,len(todo),15):
                failed=sum(not k for k in pool.map(get,todo[a:a+15]))
                if failed>5 or time.monotonic()>=end:break
            todo=sorted(chunks-checks.keys())
            if todo:time.sleep(4)
    with (out/'chunks.tsv').open('w') as f:
        print('run','offset','size','sha256',sep='\t',file=f)
        for i,v in sorted(checks.items()):
            print(RUN,i*B,min(SIZE-i*B,B),v,sep='\t',file=f)
    if not chunks-checks.keys():
        verify(fd,out)
        return fd,N
    raise ValueError('incomplete range')


def live(out,picker,reference,resume_fd=None,keep=None):
    if keep is not None and keep.exists():
        raise FileExistsError(keep)
    fd,n=acquire(out,resume_fd)
    cmd=[os.environ.get('VDB','vdb-dump'),f'/proc/self/fd/{fd}','-C','READ','-f','tab']
    first=subprocess.check_output(cmd+['-R','1-5'],pass_fds=[fd])
    sizes=list(map(len,first.splitlines()))
    print('row lengths',sizes,flush=True)
    if sizes!=[302]*5:raise ValueError('unexpected row length')
    with TemporaryDirectory(dir=out.parent) as tmp:
        fragments=Path(tmp)/'selected.gz'
        with subprocess.Popen(cmd+['-R',f'1-{n}'],pass_fds=[fd],stdout=subprocess.PIPE) as data:
            subprocess.run([picker,reference,out,str(n),fragments],stdin=data.stdout,check=True)
            data.stdout.close()
            if data.wait():raise ValueError('decoder failed')
        os.close(fd)
        measure(out,reference,fragments)
        calls(out,out)
        if keep is not None:
            with fragments.open('rb') as src, keep.open('xb') as dst:
                shutil.copyfileobj(src,dst)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('out','picker','reference'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--keep',type=Path,help='save selected pairs as gzip for cross-platform analysis')
    args=parser.parse_args()
    live(args.out,args.picker,args.reference,keep=args.keep)

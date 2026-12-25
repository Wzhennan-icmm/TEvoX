"""Revisit only the SRR12277927 target spots using the read index and original hashes."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import os
import struct
import subprocess
import sys
import time
from links import tr,mx
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
from native_fetch import Remote,objects,BLOCK
from sra_columns import directory

RUN='SRR12277927'


def locations(idx,origin,rows):
    pages={}
    for i in range(0,len(idx)-23,24):
        offset,size,count,row=struct.unpack_from('<QIIq',idx,i)
        for k in rows:
            if row<=k<row+count:
                a=origin+offset
                pages[k]=set(range(a//BLOCK,(a+size-1)//BLOCK+1))
    if pages.keys()!=rows:raise ValueError('missing read blob')
    return pages


def live(src,a,d):
    old=a/'reads'/RUN
    obj,=objects(a/'metadata',RUN,'sra')
    remote=Remote(obj)
    digest={int(r['offset'])//BLOCK:r['sha256'] for r in tr.table(old/'chunks.tsv',['archive','offset'])}
    selected={int(r['query'].split('_')[0]):r['query'] for r in tr.table(src/'main/observations.tsv',mx.OBS)
              if r['id'] in ['F0023','F0024','F0014'] and r['evidence']!='.' and r['decision']!='ORIENTATION'}
    spot={r['id']:r for r in tr.table(old/'spots.tsv.gz',['id','length','sha256'])}
    fd=os.memfd_create('subset.sra')
    os.ftruncate(fd,remote.n)
    def read_block(i):
        remote.fetch(i)
        data=remote.blocks.pop(i)
        if hashlib.sha256(data).hexdigest()!=digest[i]:raise ValueError('SRA object changed')
        if os.pwrite(fd,data,i*BLOCK)!=len(data):raise ValueError('short block write')
        print('verified',i,flush=True)
        return i
    with ThreadPoolExecutor(max_workers=6) as pool:
        ready=set(pool.map(read_block,[0,1]))
        entries={k:(p,n) for k,p,n in directory(os.pread(fd,BLOCK,0))}
        pos,n=entries['tbl/SEQUENCE/col/READ/idx0']
        pages=locations(os.pread(fd,n,pos),entries['tbl/SEQUENCE/col/READ/data'][0],set(selected))
        needed=set(range(7)).union(*pages.values())
        print('blocks',len(needed),'records',len(selected),flush=True)
        def once(i):
            try:return read_block(i)
            except OSError:return -1
        for attempt in range(2):
            todo=needed-ready
            if not todo:break
            ready.update(pool.map(once,sorted(todo)))
        if not set(range(7))<=ready:raise OSError('metadata incomplete')
        for k,q in sorted(selected.items()):
            if not pages[k]<=ready:continue
            cmd=[os.getenv('VDB','vdb-dump'),f'/proc/self/fd/{fd}','-C','HOLE_NUMBER,CLIP_QUALITY_LEFT,CLIP_QUALITY_RIGHT,READ','-R',str(k),'-f','tab']
            line=subprocess.check_output(cmd,pass_fds=[fd]).rstrip(b'\n')
            hole,l,r,sequence=line.split(b'\t')
            bases=sequence[int(l):int(r)]
            if (str(int(hole))!=q.split('_')[1] or int(l)!=int(q.split('_')[2]) or
                    hashlib.sha256(bases).hexdigest()!=spot[q]['sha256']):
                raise ValueError('spot checksum mismatch')
            with gzip.open(d/(q+'.gz'),'wb') as f:f.write(bases)
            print('validated',q,flush=True)
    os.close(fd)
    if needed-ready:raise OSError('partial raw coverage')


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))

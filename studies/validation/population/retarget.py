"""Verify archived bases for the second sample at four nominated intervals."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os
import sys
import gzip
import hashlib
import subprocess
from resample import Remote,objects,BLOCK,locations,directory,tr
from batch_score import RUNS


def revisit(root,dest,run):
    folder=root/'batch'/run
    meta={r['query']:r for r in tr.table(root/'batch/observations.tsv',['id','sample','query'])
          if r['query'].startswith(run+'.') and r['id'] in ('F0019','F0014','F0023','F0024')
          and int(r['mapq'])>=30 and int(r['left_words'])+int(r['right_words'])>0}
    for row in tr.table(root/'batch/observations.tsv',['id','sample','query']):
        if row['id']=='F0019' and row['query'].startswith(run+'.') and int(row['mapq'])>=30:
            meta[row['query']]=row
    info,=objects(root/'batch',run,'sra')
    remote=Remote(info)
    digests={int(r['offset'])//BLOCK:r['sha256'] for r in tr.table(folder/'chunks.tsv',['archive'])}
    spots={r['id']:r for r in tr.table(folder/'spots.tsv',['id'])}
    fd=os.memfd_create('source.sra')
    os.ftruncate(fd,info['size'])
    def fetch(i):
        if i in remote.blocks:return
        remote.fetch(i)
        b=remote.blocks[i]
        if hashlib.sha256(b).hexdigest()!=digests[i]:raise ValueError('wrong block')
        if os.pwrite(fd,b,i*BLOCK)!=len(b):raise ValueError('short write')
    fetch(0)
    toc={k.split('col/')[-1]:(p,n) for k,p,n in directory(remote.blocks[0])}
    for k,(a,n) in toc.items():
        if k.split('/')[0] in {'CLIP_QUALITY_LEFT','CLIP_QUALITY_RIGHT','HOLE_NUMBER','READ'} and k!='READ/data' and n:
            for i in range(a//BLOCK,(a+n-1)//BLOCK+1):fetch(i)
    a,n=toc['READ/idx0']
    lookup={int(q.split('.')[1].split('_')[0]):q for q in meta}
    pages=locations(os.pread(fd,n,a),toc['READ/data'][0],set(lookup))
    def extract(row):
        q=lookup[row]
        for i in pages[row]:fetch(i)
        cmd=[os.getenv('VDB','vdb-dump'),f'/proc/self/fd/{fd}','-C','HOLE_NUMBER,CLIP_QUALITY_LEFT,CLIP_QUALITY_RIGHT,READ','-R',str(row),'-f','tab']
        line=subprocess.check_output(cmd,pass_fds=[fd]).rstrip(b'\n')
        hole,l,r,seq=line.split(b'\t')
        x=seq[int(l):int(r)]
        if hashlib.sha256(x).hexdigest()!=spots[q.split('.')[1]]['sha256']:raise ValueError(q)
        with gzip.open(dest/(q+'.gz'),'wb') as f:f.write(x)
        print('verified',q,flush=True)
    for row in sorted(lookup,key=lambda i:meta[lookup[i]]['id']!='F0019'):extract(row)
    os.close(fd)


if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda r:revisit(Path(sys.argv[1]),Path(sys.argv[2]),r),RUNS))

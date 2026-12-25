"""Byte-range reader for public NCBI SRA source objects with integrity checks."""
from concurrent.futures import ThreadPoolExecutor
import json
import hashlib
import os
import time
import subprocess
import re

BLOCK=8*1024*1024


class Remote:
    def __init__(self,info):
        self.meta=info
        self.url=info['locations'][0]['link']
        if not re.fullmatch(r'https://sra-pub-(src-\d+|run-odp)\.s3\.amazonaws\.com/(?:sra/)?SRR\d+/[A-Za-z0-9_.-]+',self.url):
            raise ValueError('unexpected NCBI source')
        self.n=info['size']
        self.blocks={}

    def fetch(self,i):
        if i in self.blocks:return
        a=i*BLOCK
        b=min(self.n,a+BLOCK)-1
        for trial in range(10):
            data=subprocess.run(['curl','-sfS','-m','90','--range',f'{a}-{b}','-D','-',self.url],
                                capture_output=True)
            if data.returncode==0:
                body=data.stdout[a-b-1:]
                head=data.stdout[:a-b-1].lower()
                if b' 206 ' in head and f'content-range: bytes {a}-{b}/{self.n}\r\n'.encode() in head:
                    self.blocks[i]=body
                    return
            time.sleep(min(45,2**trial))
        raise OSError(f'incomplete {self.meta["name"]} block {i}: {data.stderr[:100]}')

    def preload(self,ids):
        with ThreadPoolExecutor(max_workers=5) as pool:list(pool.map(self.fetch,sorted(set(ids))))

    def checks(self):
        for i,b in sorted(self.blocks.items()):
            yield [self.meta['name'],i*BLOCK,len(b),hashlib.sha256(b).hexdigest()]


def objects(d,run,kind):
    obj=json.loads((d/(run+'.json')).read_text())['result'][0]
    if obj['bundle']!=run or obj['status']!=200:raise ValueError('wrong accession')
    return sorted([a for a in obj['files'] if a['type']==kind],key=lambda a:a['name'])


def vdbfile(obj):
    r=Remote(obj)
    if r.n>3000000000:raise ValueError('oversized VDB input')
    r.preload(range((r.n+BLOCK-1)//BLOCK))
    fd=os.memfd_create('study.sra')
    h=hashlib.md5()
    for k,data in sorted(r.blocks.items()):
        if os.write(fd,data)!=len(data):raise OSError('short write')
        h.update(data)
    if h.hexdigest()!=obj['md5']:raise ValueError('SRA hash mismatch')
    os.lseek(fd,0,0)
    return fd,r

"""Read uncompressed SRA archive directory and locate a subset of the columns.

Offsets are relative to the SRA payload. Use NCBI vdb-dump to decode
the data. A projection is private to the process and never exported.
"""
import struct
import sys
from pathlib import Path


def directory(data):
    magic,endian,version,base=struct.unpack_from('<8sIIQ',data)
    if (magic,endian,version)!=(b'NCBI.sra',0x05031988,1) or base>len(data):
        raise ValueError('Unsupported SRA archive')
    def tree(begin,limit,prefix):
        n,=struct.unpack_from('<I',data,begin)
        if not n:return
        length,=struct.unpack_from('<I',data,begin+4)
        f='B' if length<=256 else 'H' if length<=65536 else 'I'
        origin=begin+8+n*struct.calcsize(f)
        if origin+length>limit:raise ValueError('oversize directory')
        idx=struct.unpack_from(f'<{n}{f}',data,begin+8)+(length,)
        for a,b in zip(idx,idx[1:]):
            i=origin+a
            size,=struct.unpack_from('<H',data,i)
            name=prefix+data[i+2:i+2+size].decode()
            j=i+2+size+12
            kind=data[j]
            if kind==1:
                yield from tree(j+1,origin+b,name+'/')
            elif kind==2:
                if j+17!=origin+b:raise ValueError('file entry')
                start,count=struct.unpack_from('<QQ',data,j+1)
                yield name,start+base,count
            elif kind!=6:raise ValueError((kind,name))
    return list(tree(24,base,''))


if __name__=='__main__':
    for name,a,n in directory(Path(sys.argv[1]).read_bytes()):
        if n>=250000 or not name.endswith(('md5','cur','idx','idx0','idx1','idx2','data')):print(name,a,n)


def project_archive(obj,read_bytes):
    import os
    import hashlib
    from native_fetch import Remote,BLOCK
    r=Remote(obj)
    r.fetch(0)
    entries=directory(r.blocks[0])
    fd=os.memfd_create('reads.sra')
    os.ftruncate(fd,r.n)
    parts={0}
    for name,a,n in entries:
        if a+n>r.n:raise ValueError('bad file extent')
        if name=='tbl/SEQUENCE/col/READ/data':
            n=min(n,read_bytes)
        elif name.endswith('/data') and n>128*1024**2:continue
        if n:parts.update(range(a//BLOCK,(a+n-1)//BLOCK+1))
    checks=[]
    parts=sorted(parts)
    for j in range(0,len(parts),24):
        batch=parts[j:j+24]
        r.preload(batch)
        for i in batch:
            b=r.blocks.pop(i)
            if os.pwrite(fd,b,i*BLOCK)!=len(b):raise ValueError('partial block')
            checks.append((obj['name'],i*BLOCK,len(b),hashlib.sha256(b).hexdigest()))
        print('Fetched',j+len(batch),'of',len(parts),flush=True)
    return fd,checks

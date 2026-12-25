"""New Tai18E2 sample, independently acquired PacBio movies."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from links import mx,tr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
import read_live as rl
import hashlib
import subprocess
import os
import re
import struct
from sra_columns import directory
from native_fetch import Remote,objects,BLOCK

GCF='GCF_016746365.2'


def verify_archive(fd,entries,meta):
    pos,n=entries['tbl/SEQUENCE/md/cur']
    stats=os.pread(fd,n,pos)
    m=re.search(rb'BASE_COUNT(.{8}).BIO_BASE_COUNT(.{8}).SPOT_COUNT(.{8})',stats,re.DOTALL)
    if not m:raise ValueError('missing SRA statistics')
    total,bio,spots=[struct.unpack('<Q',x)[0] for x in m.groups()]
    if (int(meta['read_count']),int(meta['base_count']))!=(spots,bio) or bio>total:
        raise ValueError('ENA and biological base counts disagree')
    hashes=[]
    for name in ('READ','CLIP_QUALITY_LEFT','CLIP_QUALITY_RIGHT','HOLE_NUMBER'):
        col='tbl/SEQUENCE/col/'+name
        pos,n=entries[col+'/md5']
        md5=dict((label[1:],h) for h,label in (line.split() for line in os.pread(fd,n,pos).decode().splitlines()))
        pos,n=entries[col+'/data']
        h=hashlib.md5()
        for i in range(0,n,BLOCK):h.update(os.pread(fd,min(n-i,BLOCK),pos+i))
        if h.hexdigest()!=md5['data']:raise ValueError('bad column checksum '+name)
        hashes.append([name,n,h.hexdigest()])
    return total,bio,hashes


def live(root,base,pick,run):
    meta,=[r for r in rl.read(base/'a22/TEvoX-validation/runs/longruns.tsv') if r['run_accession']==run]
    assert meta['sample_accession']=='SAMN20511701' and meta['study_accession']=='PRJNA751209'
    n=int(meta['read_count'])
    dest=root/'batch'/run
    dest.mkdir()
    ref=rl.reference(base,GCF)
    records={r['id']:r for r in rl.read(root/'reads/targets.tsv') if r['id'] in ('F0019','F0014','F0022','F0023','F0024','F0006','F0026')}
    obj,=objects(root/'batch',run,'sra')
    remote=Remote(obj)
    remote.fetch(0)
    parts={0}
    entries={k:(pos,n) for k,pos,n in directory(remote.blocks[0])}
    for name,(a,size) in entries.items():
        if name=='tbl/SEQUENCE/col/READ/data' or not name.endswith('/data') or size<8*1024**2:
            if size:parts.update(range(a//BLOCK,(a+size-1)//BLOCK+1))
    print(run,'fetch',len(parts),flush=True)
    fd=os.memfd_create('reads.sra')
    os.ftruncate(fd,remote.n)
    remote.preload(parts)
    for i,data in remote.blocks.items():
        if os.pwrite(fd,data,i*BLOCK)!=len(data):raise OSError('short write')
    rl.write(dest/'chunks.tsv','archive offset length sha256'.split(),remote.checks())
    del remote
    total,bio,checks=verify_archive(fd,entries,meta)
    rl.write(dest/'storage.tsv',['column','bytes','md5'],checks)
    print(run,'SRA total',total,'ENA biological',bio,flush=True)
    with TemporaryDirectory(dir=dest) as tmp:
        wings=Path(tmp)/'flanks'
        with wings.open('w') as f:
            for c,s in rl.fasta_records(ref):
                for k,t in records.items():
                    if c==t['contig']:
                        a,b=int(t['start']),int(t['end'])
                        print(k,s[a-1024:a-24].decode(),s[b+24:b+1024].decode(),file=f)
        cmd=[os.getenv('VDB','vdb-dump'),f'/proc/self/fd/{fd}','-C','HOLE_NUMBER,CLIP_QUALITY_LEFT,CLIP_QUALITY_RIGHT,READ','-R',f'1-{n}','-f','tab']
        with subprocess.Popen(cmd,pass_fds=[fd],stdout=subprocess.PIPE) as p:
            proc=subprocess.Popen([pick,wings,'rs'],stdin=p.stdout,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            p.stdout.close()
            data,log=proc.communicate()
            if p.wait() or proc.returncode:raise RuntimeError('archive extraction failed')
    os.close(fd)
    counts=list(map(int,log.split()))
    print(run,counts,flush=True)
    if counts[:2]!=[n,total] or counts[-1]!=data.count(b'>'):raise ValueError('wrong reads')
    rl.write(dest/'counts.tsv','run sample spots bases clipped length800 selected bio_bases'.split(),
             [[run,meta['sample_accession'],*counts,bio]])
    lines=data.splitlines()
    rl.write(dest/'spots.tsv','id length sha256'.split(),((h[1:].decode(),len(s),hashlib.sha256(s).hexdigest())
          for h,s in zip(lines[::2],lines[1::2])))
    rl.write(dest/'targets.tsv',tr.TARGET,([r[k] for k in tr.TARGET] for r in records.values()))
    rl.map_spots(data,ref,dest)
    rl.compact(dest,rl.FIELDS)


if __name__=='__main__':live(*map(Path,sys.argv[1:4]),sys.argv[4])

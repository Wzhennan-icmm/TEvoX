"""Targeted screen of PacBio SRA spots, then placement against an entire assembly."""
from collections import defaultdict
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from native_fetch import objects,vdbfile
from compact import compact
from sra_columns import project_archive
from orth_map import read,write,reference,fasta_records

RUNS={'SRR12277927':('GCF_016746365.2',653928),
      'SRR12282725':('santomea',653928),
      'SRR10523781':('GCF_003286155.1',328038)}
FIELDS='query length qstart qend strand contig tlength tstart tend matches span mapq primary cigar'.split()


def host(panel,ref,asm,path):
    rows=defaultdict(list)
    for r in read(panel/'orth/extra.tsv'):
        if r['assembly']==asm and r['allele'] in ('LONG','SHORT'):
            rows[r['contig']].append(r)
    records=[]
    with path.open('w') as f:
        for c,s in fasta_records(ref):
            for r in rows.pop(c,[]):
                a,b=int(r['start']),int(r['end'])
                if a<1024 or b+1024>len(s):raise ValueError('truncated flanks')
                l,u=s[a-1024:a-24],s[b+24:b+1024]
                print(r['locus_id'],l.decode(),u.decode(),file=f)
                records.append([r['locus_id'],c,a,b,hashlib.sha256(l+u).hexdigest()])
    if rows or not records:raise ValueError('missing flanks')
    return records


def fetch(panel,run,selector,tmp,out):
    asm,n=RUNS[run]
    info,=objects(panel/'metadata',run,'sra')
    rs=run!='SRR10523781'
    if rs:
        fd,checks=project_archive(info,2304*1024**2)
    else:
        fd,remote=vdbfile(info)
        checks=list(remote.checks())
        del remote
    write(out/'chunks.tsv','archive offset length sha256'.split(),checks)
    print(run,'reading',n,'spots',flush=True)
    cols='HOLE_NUMBER,CLIP_QUALITY_LEFT,CLIP_QUALITY_RIGHT,READ' if rs else 'NAME,READ'
    command=[os.getenv('VDB','vdb-dump'),f'/proc/self/fd/{fd}','-C',cols,'-R',f'1-{n}','-f','tab']
    with subprocess.Popen(command,pass_fds=[fd],stdout=subprocess.PIPE) as p:
        sub=subprocess.Popen([selector,tmp/'wings','rs' if rs else 'sequel'],
                             stdin=p.stdout,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        p.stdout.close()
        data,log=sub.communicate()
        status=p.wait()
    os.close(fd)
    print(run,status,sub.returncode,log[:500],flush=True)
    if status or sub.returncode:raise RuntimeError('SRA extraction failed')
    counts=list(map(int,log.split()))
    if counts[0]!=n or counts[-1]!=data.count(b'>'):raise ValueError('incomplete run')
    write(out/'counts.tsv','run assembly spots bases trimmed_bases length800 selected'.split(),
          [[run,asm,*counts]])
    return data


def map_spots(data,ref,folder):
    cmd=['minimap2','-t','2','-x','map-pb','-c','--eqx','-N','10','-p','0.5',ref,'-']
    rows=[]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as p:
        raw,_=p.communicate(data)
        if p.returncode:raise RuntimeError('mapping failed')
    for line in raw.decode().splitlines():
        cols=line.split('\t')
        attrs={t[:2]:t[5:] for t in cols[12:]}
        rows.append([*cols[:12],attrs['tp'],attrs['cg']])
    write(folder/'map.tsv.gz',FIELDS,rows)
    print('Mapped',len(rows),'records',flush=True)


def live(base,panel,d,selector,run):
    out=d/run
    out.mkdir(parents=True,exist_ok=True)
    asm,n=RUNS[run]
    ref=reference(base,asm)
    genome,=[r for r in read(panel/'orth/references.tsv') if r['assembly']==asm]
    digest=hashlib.sha256()
    with ref.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):
            digest.update(block)
    if digest.hexdigest()!=genome['sha256']:
        raise ValueError('wrong native assembly')
    if any(out.iterdir()):
        raise ValueError('choose a fresh run folder')
    with TemporaryDirectory(dir=d) as tmpdir:
        tmp=Path(tmpdir)
        records=host(panel,ref,asm,tmp/'wings')
        write(out/'targets.tsv','id contig start end flank_sha256'.split(),records)
        data=fetch(panel,run,selector,tmp,out)
        lines=data.splitlines()
        write(out/'spots.tsv.gz','id length sha256'.split(),
              ((h[1:].decode(),len(s),hashlib.sha256(s).hexdigest()) for h,s in zip(lines[::2],lines[1::2])))
        map_spots(data,ref,out)
        compact(out,FIELDS)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:5]),sys.argv[5])

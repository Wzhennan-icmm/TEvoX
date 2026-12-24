"""Check full spans of the independent WGS shortlist against annotated transcripts."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import subprocess
from copies_measure import GCF, assembly, write, read, fasta
from tevox_transcripts import build_transcripts

EVIDENCE='locus_id length yakuba yak_start yak_end yak_strand yak_matches erecta ere_start ere_end ere_strand ere_matches'.split()
FLAGS='locus_id host'.split()


def scan(base,probes,scanner,sp):
    t=GCF[sp]
    gff=next((base/'a9/genomes').glob(t+'*gff.gz'))
    _,seq,_=build_transcripts(sp,assembly(base,t),gff)
    print('loaded',sp,flush=True)
    lines=subprocess.check_output([scanner,probes,'/dev/stdin','first'],input=seq).decode().splitlines()
    hits={}
    for line in lines:
        mode,k,*v=line.split()
        if mode=='H':
            hits[k]=v
    print('hits',sp,len(hits),flush=True)
    return hits


def measure(base,src,scanner,dst):
    with TemporaryDirectory(dir=dst.parent) as tmp:
        probes=Path(tmp)/'seed.txt'
        lengths={}
        with probes.open('w') as f:
            for k,s in fasta(src):
                b=s[120:-120]
                if len(b)<12 or set(b)-set('ACGT'):
                    raise ValueError('invalid probe '+k)
                lengths[k]=len(b)
                print(k,b,file=f)
        if len(lengths)!=27028:
            raise ValueError('incomplete WGS panel')
        with ThreadPoolExecutor(max_workers=2) as ex:
            left,right=ex.map(lambda sp:scan(base,probes,scanner,sp),GCF)
        null=['.']*5
        write(dst/'seed_evidence.tsv.gz',EVIDENCE,
              ([k,n,*left.get(k,null),*right.get(k,null)] for k,n in sorted(lengths.items())))


def reduce(src,out,expected=27028):
    rows={}
    for r in read(src/'seed_evidence.tsv.gz'):
        if list(r)!=EVIDENCE:
            raise ValueError('invalid columns')
        k=r['locus_id']
        n=int(r['length'])
        if k in rows or n<12:
            raise ValueError('invalid seed '+k)
        host=False
        for prefix,sp in [('yak','yakuba'),('ere','erecta')]:
            a,b,z,m=[r[prefix+'_'+x] for x in ('start','end','strand','matches')]
            if r[sp]=='.':
                if {a,b,z,m}!={'.'}:
                    raise ValueError('partial hit '+k)
                continue
            if z not in ('+','-') or int(a)<0 or int(b)-int(a)!=n or not 4*n<=5*int(m)<=5*n:
                raise ValueError('bad cDNA hit '+k)
            host=True
        rows[k]=int(host)
    if len(rows)!=expected:
        raise ValueError('missing seed rows')
    print('flagged',sum(rows.values()),'of',len(rows))
    write(out/'seed_hosts.tsv.gz',FLAGS,sorted(rows.items()))


if __name__=='__main__':
    args=list(map(Path,sys.argv[2:]))
    if sys.argv[1]=='live':
        measure(*args)
        reduce(args[-1],args[-1])
    else:
        reduce(*args)

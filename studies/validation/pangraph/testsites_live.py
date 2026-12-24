"""Generate four independent probe types at each of 15 yakuba representatives."""
from copies_measure import assembly,GCA,GCF,read,write,fasta,fasta_records
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import sys,subprocess

TARGETS={'yakuba':GCF['yakuba'],'erecta':GCF['erecta'],'ereGCA':GCA['erecta'],'dm6':'dm6','droSim1':'droSim1','droSec1':'droSec1'}
FIELDS='query length qstart qend strand contig tlength tstart tend matches span mapq cigar'.split()


def run(base,folder,scanner):
    seed=base/'a21/seeds'
    keys={k:r['center'] for r in read(seed/'bundle/groups.tsv') if r['center'] in {'S002410','S003580'} for k in r['members'].split(',')}
    hits=defaultdict(list)
    for r in read(seed/'bundle/places.tsv.gz'):
        if r['key'] in keys:
            hits[r['contig']].append((r['key'],int(r['start']),int(r['end'])))
    contexts={k:s for k,s in fasta(seed/'contexts.fa') if k in keys}
    probes,meta=[],[]
    with (folder/'queries.txt').open('w') as q:
        for c,sequence in fasta_records(assembly(base,TARGETS['yakuba'])):
            for k,a,b in hits.pop(c,[]):
                if a<1500 or b+1500>len(sequence) or contexts[k]!=sequence[a-120:b+120].decode():
                    raise ValueError('wrong projection '+k)
                x,y,z=sequence[a-1500:a].decode(),sequence[a:b].decode(),sequence[b:b+1500].decode()
                meta.append([k,keys[k],c,a,b])
                for mode,text in [('L',x),('R',z),('N',x+y+z),('J',x+z)]:
                    probes.append('>'+k+mode+'\n'+text+'\n')
                print(k,y,file=q)
    if hits or len(meta)!=15:
        raise ValueError('unexpected representatives')
    meta.sort()
    write(folder/'bundle/source.tsv','key center contig start end'.split(),meta)
    data=''.join(probes).encode()
    def map_one(id):
        t=TARGETS[id]
        path=base/'fly'/(t+'.fa') if t.startswith('dro') else assembly(base,t)
        cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','13','-w','7','-N','30','-m','40','-s','40','-p','0.4',path,'-']
        out=subprocess.check_output(cmd,input=data,stderr=subprocess.DEVNULL)
        rows=[]
        for line in out.decode().splitlines():
            fields=line.split('\t')
            cigar=next(x[5:] for x in fields[12:] if x.startswith('cg:Z:'))
            rows.append([*fields[:12],cigar])
        write(folder/'bundle'/(id+'.tsv.gz'),FIELDS,rows)
        print(id,len(rows),flush=True)
    def copy_one(id):
        path=assembly(base,TARGETS[id])
        lines=subprocess.check_output([scanner,folder/'queries.txt',path,'scan'],text=True)
        with (folder/'bundle'/(id+'.copies.tsv')).open('w') as dest:
            dest.write(lines)
        print(id,'copy hits',lines.count('H\t'),flush=True)
    with ThreadPoolExecutor(max_workers=2) as executor:
        jobs=[executor.submit(map_one,k) for k in TARGETS]
        jobs.extend(executor.submit(copy_one,k) for k in ('erecta','ereGCA'))
        for future in jobs:
            future.result()


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

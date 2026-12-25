"""Measure Pao projections and independent exterior arms across the fly panels."""
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
from nest_measure import GCF,GCA,read,write,fasta_records,genomes,project,FIELDS,classify
from testsites_score import near
from family_scan import rc

Y=GCF['yakuba']
FOCAL=(Y,'santomea','teissieri')
KEYS='id target contig a b strand state'.split()
ANCHOR='target query hits unique competition contig strand qstart qend tstart tend mapq pairs matches span near'.split()


def inputs(b):
    src=b/'a22/TEvoX-validation/nest'
    tags={(r['contig'],r['end']):r['query'][:-1] for r in read(src/'sources.tsv') if r['query'].endswith('L')}
    copies=defaultdict(list)
    for x in read(src/'copies.tsv'):
        t=x['target']
        if t not in FOCAL:continue
        name=tags[x['contig'],x['start']] if t==Y else t[0].upper()+'%02d'%(1+len(copies[t]))
        copies[t].append((name,t,x['contig'],int(x['start']),int(x['end']),x['strand'],x['decision']))
    return copies


def get_queries(b,d,paths):
    copies=inputs(b)
    rows=[]
    probes=(b/'a21/outer/queries.fa').read_text()
    for t in FOCAL:
        rows.extend(copies[t])
        by=defaultdict(list)
        for name,_,c,x,y,z,state in copies[t]:
            by[c].append((name,x,y))
        for c,s in fasta_records(paths[t]):
            for name,a,u in by.pop(c,[]):
                for side,pos in [('L',a),('R',u)]:
                    for off in ([0,5000,10000,15000,20000] if name=='F0014' else [0]):
                        start=pos-5000-off if side=='L' else pos+off
                        part=s[start:start+5000].decode()
                        if len(part)!=5000:raise ValueError('outer probe truncated')
                        k=name if not off else name+'.'+str(off)
                        probes+='>'+k+side+'\n'+part+'\n'
            if not by:break
        if by:raise ValueError('missing contig')
    write(d/'origins.tsv',KEYS,rows)
    return probes


def measure(t,path,probes):
    cmd=['minimap2','-x','asm20','-t','2','-k','13','-w','7','-m','80','-s','80','-c',
         '--eqx','-N','2000','-p','0.05',path,'-']
    output=subprocess.check_output(cmd,input=probes,text=True,stderr=subprocess.DEVNULL)
    arms={n[1:]:[] for n in probes.splitlines() if n.startswith('>') and n[1:] not in ['full','short']}
    centers=[]
    for line in output.splitlines():
        f=line.split('\t')
        r=dict(zip(FIELDS,[*f[:12],next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))]))
        k=r['query']
        if k in ('full','short'):
            if int(r['qstart'])>576 or int(r['qend'])<776:continue
            verdict=classify(r)
            if verdict:
                centers.append([t,*[r[c] for c in FIELDS]])
        elif int(r['span'])>=1000 and 4*int(r['matches'])>=3*int(r['span']):
            m=project(r)
            if len(m)<1000:continue
            val=near(m,5000 if k.endswith('L') else 0,k.endswith('L'))
            arms[k].append((int(r['mapq']),len(m),r,val))
    stats=[]
    for k,a in sorted(arms.items()):
        keep=[v for v in a if 30<=v[0]<255]
        rival=sum(q<30 and n>=4000 and int(r['matches'])*20>=17*int(r['span']) for q,n,r,v in a)
        row=[t,k,len(a),len(keep),rival]
        if len(keep)==1:
            q,n,r,v=keep[0]
            row.extend([r[c] for c in 'contig strand qstart qend tstart tend mapq'.split()])
            row.extend([n,r['matches'],r['span'],v if v is not None else '.'])
        else:row.extend(['.']*(len(ANCHOR)-len(row)))
        stats.append(row)
    return centers,stats


def live(b,d):
    d.mkdir(exist_ok=True,parents=True)
    paths={t:p for t,_,p in genomes(b)}
    probes=get_queries(b,d,paths)
    refs={r['assembly']:r for r in read(b/'a22/TEvoX-validation/family/assemblies.tsv')}
    old=['GCF_016746365','santomea','teissieri','GCA_047112585','droYak2','orena','GCF_003286155']
    centers,arms,done=[],[],[]
    for t in old+sorted(set(paths)-set(old)):
        path=paths[t]
        h=sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(2**20),b''):h.update(block)
        if h.hexdigest()!=refs[t]['sha256']:raise ValueError('input changed')
        hit,outer=measure(t,path,probes)
        print(t,len(hit),sum(r[3]==1 for r in outer),flush=True)
        centers+=hit
        arms+=outer
        done.append([t,refs[t]['species'],refs[t]['file'],h.hexdigest()])
        write(d/'centers.tsv.gz',['target',*FIELDS],centers)
        write(d/'anchors.tsv',ANCHOR,arms)
        write(d/'genomes.tsv','assembly species file sha256'.split(),done)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))

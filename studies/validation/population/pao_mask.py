"""Use distinct host sequences exterior to repeat annotations as anchor checks."""
from tempfile import TemporaryDirectory
from pao_live import (FOCAL,Y,GCA,Path,sys,read,write,genomes,fasta_records,
                      project,defaultdict,subprocess,FIELDS,sha256)
from family_context import hsp
import re

L=25000
WIDTH=1000


def masks(b,d):
    jobs=defaultdict(lambda:defaultdict(list))
    for r in read(d/'origins.tsv'):
        jobs[r['target']][r['contig']].append(r)
    paths={t:p for t,_,p in genomes(b)}
    flanks={}
    meta={}
    for t in FOCAL:
        for c,s in fasta_records(paths[t]):
            for r in jobs[t].pop(c,[]):
                for z,cut in [('L',int(r['a'])),('R',int(r['b']))]:
                    lo,hi=(max(0,cut-L),cut) if z=='L' else (cut,min(len(s),cut+L))
                    k=r['id']+z
                    meta[k]=(t,c,lo,hi)
                    flanks[k]=s[lo:hi].decode()
            if not jobs[t]:break
    with TemporaryDirectory(dir=d) as tmp:
        q=Path(tmp)/'outer.fa'
        with q.open('w') as f:
            for k,x in sorted(flanks.items()):print('>'+k,x,sep='\n',file=f)
        covered=defaultdict(set)
        for r in hsp(q,b/'a20/clean/library.fa','1e-8','11'):
            if int(r[7])>=75 and int(r[6])*4>=3*int(r[7]):
                covered[r[0]].update(range(int(r[2])-1,int(r[3])))
    probes=''
    rows=[]
    for k,x in sorted(flanks.items()):
        t,c,lo,hi=meta[k]
        masked=''.join('N' if i in covered[k] else j for i,j in enumerate(x))
        candidates=[m.span() for m in re.finditer('[ACGT]{300,}',masked)]
        if k.endswith('L'):candidates.reverse()
        record=[k,t,c,lo,hi,len(covered[k])]
        for a,u in candidates:
            if k.endswith('L'):a=max(a,u-WIDTH)
            else:u=min(a+WIDTH,u)
            text=x[a:u]
            if len({text[i:i+9] for i in range(len(text)-8)})<.8*(len(text)-8):continue
            probes+='>'+k+'\n'+text+'\n'
            delta=len(x)-u if k.endswith('L') else a
            record.extend([a+lo,u+lo,delta,len(text),sha256(text.encode()).hexdigest()])
            break
        else:record.extend(['.']*5)
        rows.append(record)
    write(d/'unmasked.tsv','query source contig first last masked start end distance length digest'.split(),rows)
    return probes


def live(b,d):
    paths={t:p for t,_,p in genomes(b)}
    probes=masks(b,d)
    data=[]
    for t in (*FOCAL,GCA['yakuba'],'droYak2','orena','GCF_003286155'):
        cmd=['minimap2','-x','asm20','-t','1','-k','11','-w','5','-m','40','-s','40','-c',
             '--eqx','-N','300','-p','0.1',paths[t],'-']
        hits=defaultdict(list)
        for line in subprocess.check_output(cmd,input=probes,text=True,stderr=subprocess.DEVNULL).splitlines():
            f=line.split('\t')
            r=dict(zip(FIELDS,[*f[:12],next(v[5:] for v in f[12:] if v.startswith('cg:Z:'))]))
            if int(r['span'])<200:continue
            m=project(r)
            if 5*len(m)<4*int(r['length']) or 4*int(r['matches'])<3*int(r['span']):continue
            hits[r['query']].append([t,*[r[key] for key in FIELDS[:-1]],len(m)])
        for k in sorted(hits):data.extend(hits[k])
        print(t,len(data),flush=True)
    write(d/'local.tsv.gz',['target',*FIELDS[:-1],'paired'],data)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))

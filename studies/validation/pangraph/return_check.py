"""Long-span placement and independent return of the two observed target arms."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from cross_live import genome, assembly, rc
from testsites_live import TARGETS, FIELDS, read, write
from testsites_score import project, near, count

SHELL=1500


def panel(root,name):
    d=root/name
    return d/'bundle' if (d/'bundle').is_dir() else d


def reference(b,key):
    name=TARGETS[key]
    return b/'fly'/(name+'.fa') if name.startswith('dro') else assembly(b,name)


def eligible(src):
    rows=[r for r in read(src/'sample.tsv') if r['mode']=='linear' and r['local']=='PASS']
    return {(r['locus_id'],r['sample']):r for r in rows}


def measure(base,d,mode='initial'):
    d.mkdir()
    src=base/'a21/cross/bundle/target_pair'
    ext={r['key']:int(r['group_extension']) for r in read(src/'extensions.tsv')}
    loci=eligible(src)
    jobs=defaultdict(lambda:defaultdict(list))
    for r in read(base/'a21/testsites/bundle/source.tsv'):
        if r['key'] in {k for k,t in loci}:jobs['yakuba'][r['contig']].append(r)
    words={}
    queries=defaultdict(dict)
    for c,seq,r in genome(reference(base,'yakuba'),jobs.pop('yakuba')):
        k=r['key']
        x,y=int(r['start'])-ext[k],int(r['end'])+ext[k]
        words[k]=seq[x:x+2].decode()
        if words[k]!=seq[y-2:y].decode():raise ValueError('repeat mismatch')
        host=(seq[x+1-SHELL:x+1]+seq[y-1:y-1+SHELL]).decode()
        for (a,t),row in loci.items():
            if a==k:
                queries[t][k]=host
                jobs[t][row['contig']].append(row)
    pairs=[]
    for t,jobs_t in sorted(jobs.items()):
        for c,seq,row in genome(reference(base,t),jobs_t):
            k,cut=row['locus_id'],int(row['cut'])
            host=seq[cut-SHELL:cut+SHELL].decode()
            if row['strand']=='-':host=rc(host)
            pairs.append([k,t,int(host[SHELL-1:SHELL+1]==words[k])])
            queries['yakuba'][k+'.'+t+'.L']=host[:SHELL]
            queries['yakuba'][k+'.'+t+'.R']=host[SHELL:]
    write(d/'words.tsv',['locus_id','sample','same_pair'],pairs)
    def align(t):
        cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','13','-w','7','-N','30',
             '-m','40','-s','40','-p','0.4',reference(base,t),'-']
        if mode=='sensitive':
            # Shorter minimizers and a scoring model less prone to arm clipping.
            cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','11','-w','5','-N','30',
                 '-m','40','-s','40','-p','0.4','-A','2','-B','3','-O','5,25','-E','2,1',
                 '-z','400,200',reference(base,t),'-']
        elif mode!='initial':
            raise ValueError('unknown projection mode')
        data=''.join('>'+k+'\n'+q+'\n' for k,q in queries[t].items())
        rows=[]
        for line in subprocess.check_output(cmd,input=data,text=True,stderr=subprocess.DEVNULL).splitlines():
            f=line.split('\t')
            rows.append([t,*f[:12],next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))])
        return rows
    with ThreadPoolExecutor(max_workers=3) as pool:
        write(d/'alignments.tsv.gz',['target',*FIELDS],
              (r for batch in pool.map(align,sorted(queries)) for r in batch))


if __name__=='__main__':
    measure(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])

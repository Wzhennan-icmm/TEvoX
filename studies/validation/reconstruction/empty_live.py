"""Score independent proximal windows and generate distal return queries."""
from collections import defaultdict
from pathlib import Path
import gzip
import subprocess
import sys
from empty_map import read,write,genome,fasta_records,oriented,rev,INNER,OUTER,PLUS
import empty


def inputs(fly,outer,db,target,tmpl,dna,anchors):
    for row in anchors:
        k,g,status,chrom,strand,left,right,src=row
        if status!='PAIRED':
            continue
        start=min(left,right)-700
        stop=max(left,right)+700
        a,b=(start,stop) if strand=='+' else (-stop,-start)
        if a<0 or b>len(db[chrom]):
            continue
        interval=bytes(db[chrom][a:b])
        if strand=='-':
            interval=rev(interval)
        markers=[]
        for sp in INNER[:2]:
            body=dna[k,sp][250:-250] if sp!=g else b''
            markers.append(body or b'.')
        for donor in src.split(','):
            q=dna[k,donor]
            if not q or donor==g:
                raise ValueError('missing or self donor')
            yield (k.encode(),donor.encode(),q[:250],q[-250:],interval,
                   str(left-start).encode(),str(right-start).encode(),*markers)


def proximal(d,fly,outer,work):
    tmpl=empty.positions(d)
    dna={}
    for g in INNER:
        db=dict(fasta_records(genome(g,fly,outer)))
        for k,src in tmpl.items():
            if g in src:
                dna[k,g]=oriented(db,src[g],250)
        del db
    audit=[]
    ret=work/'return.fa'
    with ret.open('wb') as f:
        for target in OUTER+INNER+PLUS:
            anchors=empty.extract_arms(d,target,tmpl)
            loc=work.parent/'genomes' if target in PLUS else outer
            db=dict(fasta_records(genome(target,fly,loc)))
            info={r[0]:dict(zip(empty.ARM_FIELDS,r)) for r in anchors}
            jobs=b''.join(b' '.join(cols)+b'\n' for cols in inputs(fly,outer,db,target,tmpl,dna,anchors))
            result=subprocess.run([work/'dp'],input=jobs,stdout=subprocess.PIPE,check=True)
            scores=defaultdict(list)
            for t in result.stdout.decode().splitlines():
                k,g,l,r,*rest=t.split()
                x=info[k]
                offset=min(x['left'],x['right'])-700
                rec=(k,target,g,int(l)+offset,int(r)+offset,*rest)
                if len(rec)!=len(empty.METRICS):
                    raise ValueError(t)
                scores[k].append(dict(zip(empty.METRICS,map(str,rec))))
                audit.append(rec)
            for k in sorted(scores):
                assigned=empty.assign(info[k],scores[k],tmpl[k],set())
                rec=dict(zip(empty.CALL_FIELDS,(k,target,*assigned)))
                if rec['state']=='?':
                    continue
                arm=oriented(db,rec,7000)
                if not arm:
                    continue
                for side,seq in [('L',arm[:2500]),('R',arm[-2500:])]:
                    if seq.count(b'N')>len(seq)//20:
                        continue
                    f.write(('>'+k+'|'+target+'|'+side+'\n').encode()+seq+b'\n')
            print(target,len(scores),'intervals tested',flush=True)
            del db
    write(d/'proximal.tsv',empty.METRICS,audit)


def returns(d,fly,outer,work,exe):
    for g in INNER:
        cmd=[str(exe),'-t1','-x','asm20','-c','-k15','-w10','-A2','-B3','-O6,24','-E2,1',
             '-n4','-m50','-s100','-p0.4','-N20',str(genome(g,fly,outer)),str(work/'return.fa')]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc,gzip.open(d/('return_'+g+'.paf.gz'),'wt') as out:
            for line in proc.stdout:
                r=line.decode().split()
                if r[0].split('|')[1]==g:
                    continue
                print(*r[:12],*(k for k in r[12:] if k.startswith(('tp:','AS:','s1:','s2:'))),file=out,sep='\t')
            if proc.wait():
                raise RuntimeError(g)


def run(root,fly,outer,work,exe):
    d=work/'bundle'
    from empty_map import scan
    scan(root,fly,work.parent/'genomes',work,exe,PLUS)
    proximal(d,fly,outer,work)
    returns(d,fly,outer,work,exe)
    (d/'prior.tsv').write_bytes((root/'evidence/long.tsv').read_bytes())
    (d/'groups.tsv').write_bytes((root/'inputs/groups.tsv').read_bytes())
    empty.assemble(d,d)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

"""Separate repeat rediscovery, known neighborhoods and unassigned previous positions."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_discover import COORDS,read,write,fasta_records,trace

LABEL={'yakuba':'droYak2','erecta':'droEre1'}
AGG={'yakuba':'yakGCA','erecta':'ereGCA'}
W=1200
PRIOR=['locus_id','sample','contig','start','end']


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def make(fly,prior,renew,previous,out):
    out.mkdir()
    db=rows(prior/'positions.tsv')
    seeds=[]
    for g,n in LABEL.items():
        genome=dict(fasta_records(fly/(n+'.fa')))
        with (out/(g+'.fa')).open('wb') as f:
            for r in db:
                if r['genome_id']!=n:
                    continue
                k=r['locus_id']
                a,b=int(r['start']),int(r['end'])
                dna=genome[r['contig']]
                if a<W or b+W>len(dna):
                    raise ValueError('edge')
                f.write(('>'+k+'\n').encode()+dna[a-W:b+W]+b'\n')
                seeds.append((k,g,r['contig'],a,b))
        del genome
    write(out/'original.tsv',PRIOR,seeds)
    prior_ids={r[0] for r in seeds}
    reverse={n:g for g,n in AGG.items()}
    mapped=[]
    for r in rows(previous/'carriers/return/calls.tsv'):
        if (r['genome_id'] in reverse and r['locus_id'] in prior_ids and r['state']=='F'
                and r['strong']=='1'):
            mapped.append((r['locus_id'],reverse[r['genome_id']],r['contig'],r['start'],r['end']))
    write(out/'previous.tsv',PRIOR,mapped)
    old=[]
    for i,r in enumerate(rows(renew/'both.tsv'),1):
        for g in LABEL:
            names=('contig','start','end') if r['species']==g else ('other','x','y')
            old.append((f'R{i:06d}',g,*(r[k] for k in names)))
    if len(old)!=3674 or len(prior_ids)!=270:
        raise ValueError('unexpected study panel')
    old.extend([('MARINA','yakuba','CM105144.1',18671960,18672444),
                ('MARINA','erecta','CM120429.1',18622873,18623351)])
    write(out/'gca.tsv',PRIOR,old)


def transfer(project,out):
    result=[]
    prev={(r['locus_id'],r['sample']):(r['contig'],int(r['start']),int(r['end']))
          for r in read(project/'previous.tsv',PRIOR)}
    info=[]
    for g in LABEL:
        good=defaultdict(list)
        with gzip.open(project/(g+'.paf.gz'),'rt') as f:
            for line in f:
                k,n,lo,hi,s,t,_,a,b,_,_,mq,*tags=line.rstrip().split('\t')
                n,lo,hi,a,b,mq=map(int,(n,lo,hi,a,b,mq))
                if lo>W-500 or hi<n-W+500:
                    continue
                if s=='-':
                    lo,hi=n-hi,n-lo
                cigar=next(z[5:] for z in tags if z.startswith('cg:Z:'))
                x,y,m,u,v=trace(cigar,lo,a,hi,b)(W,n-W)
                if u>=60 and v>=165:
                    confirmed=('tp:A:P' in tags and 35<=mq<255 and u>=80 and v>=210
                               and m>=.65*max(n-2*W,y-x) and y>x)
                    good[k].append(((t,x,y),confirmed))
        for r in read(project/'original.tsv',PRIOR):
            if r['sample']!=g:
                continue
            k=r['locus_id']
            hits=good[k]
            fresh=hits[0][0] if len(hits)==1 and hits[0][1] else None
            old=prev.get((k,g))
            for span in sorted({fresh,old}-{None}):
                result.append((k,g,*span))
            info.append((k,g,len(hits),int(bool(fresh)),int(bool(old)),int(bool(old or fresh))))
    write(out/'transfers.tsv', 'locus_id sample hits primary prior resolved'.split(),info)
    write(out/'projected.tsv', PRIOR,result)
    print('Transferred',Counter((g,fresh,prior) for k,g,n,fresh,prior,z in info),
          Counter(Counter(k for k,g,n,f,p,z in info if z).values()))
    return result


def compare(d,project,out,extra=None):
    out.mkdir(exist_ok=True)
    loci=transfer(project,out)
    for r in read(project/'gca.tsv',PRIOR):
        loci.append((r['locus_id'],r['sample'],r['contig'],int(r['start']),int(r['end'])))
    index=defaultdict(list)
    for code,g,c,x,y in loci:
        index[g,c].append((code,x,y))
    report=[]
    counts=Counter()
    for arm in ([str(extra)] if extra else ['main','supplement']):
        queries=defaultdict(list)
        source=(d/extra if extra else d if arm=='main' else d/'rescue')
        for r in read(source/'coords.tsv',COORDS):
            queries[r['locus_id']].append(r)
        for k,rs in queries.items():
            assert len(rs)==2
            overlap=set()
            close=set()
            same=defaultdict(set)
            for r in rs:
                a,b=int(r['start']),int(r['end'])
                for code,x,y in index[r['sample'],r['contig']]:
                    shared=min(b,y)-max(a,x)
                    if shared>=-50000:
                        close.add(code)
                    if shared>0:
                        overlap.add(code)
                    if shared*2>=max(y-x,b-a):
                        same[code].add(r['sample'])
            both={code for code,gs in same.items() if len(gs)==2}
            groups=[{z for z in overlap if z.startswith(p)} for p in 'URM']
            sets=[*groups,both,close]
            tier=r['tier']
            report.append((arm,k,tier,*[','.join(sorted(z)) or '.' for z in sets]))
            for label in ('ALL',tier):
                for event,flag in zip('loci U R MARINA overlap both within_50kb'.split(),
                                      (True,*groups,overlap,both,close)):
                    counts[arm,label,event]+=int(bool(flag))
    write(out/'overlaps.tsv','arm locus_id tier U R MARINA reciprocal_both within_50kb'.split(),report)
    write(out/'totals.tsv',['arm','tier','category','n'],[(*k,v) for k,v in sorted(counts.items())])


if __name__=='__main__':
    {'make':make,'compare':compare}[sys.argv[1]](*map(Path,sys.argv[2:]))

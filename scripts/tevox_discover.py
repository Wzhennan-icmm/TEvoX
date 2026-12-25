#!/usr/bin/env python3
"""Discover matching long alleles across two genomes using multiple shorter controls.

All input FASTAs are plain text. Supply an independent carrier EQX PAF
with the first carrier as query. No annotation or tree is used for selection.
"""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
from typing import NamedTuple

from tevox_orthology import edit_distance
from tevox_locate import fasta_records

VERSION='0.5.0-alpha.22'
COMP=bytes.maketrans(b'ACGT',b'TGCA')
FIELDS=('control chrom left_cut left_max right_cut right_max first_contig first_start first_end '
        'first_strand second_contig second_start second_end second_strand crossings '
        'endpoint_error matching inner outer near_ed far_ed mask').split()
COORDS='locus_id sample contig start end strand tier controls'.split()


class Gap(NamedTuple):
    genome: str
    chrom: str
    cut: int
    last: int
    contig: str
    start: int
    end: int
    strand: str

    @property
    def size(self):
        return self.end-self.start


def write(path,fields,rows):
    with path.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)


def read(path,fields):
    with path.open() as f:
        data=csv.DictReader(f,delimiter='\t')
        if data.fieldnames!=fields:
            raise ValueError('bad header in '+str(path))
        for row in data:
            if None in row or not all(row.values()):
                raise ValueError('incomplete row in '+str(path))
            yield row


def collect(path,controls):
    found=[]
    idx=-1
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#control\t'):
                idx+=1
                if int(line.split()[1])!=idx or idx>=len(controls):
                    raise ValueError('incorrect control order')
                continue
            c,x,z,t,a,b,s,n,score=line.split()
            g=Gap(controls[idx],c,int(x),int(z),t,int(a),int(b),s)
            if (idx<0 or g.cut<0 or g.last<g.cut or g.start<0 or not 28<=g.size<=12000
                    or s not in ('+','-') or not 0<=int(score)<=2*int(n)):
                raise ValueError('invalid seed interval')
            found.append(g)
    if idx+1!=len(controls):
        raise ValueError('missing scan')
    return found


def pair_candidates(left,right):
    groups=defaultdict(list)
    for b in right:
        groups[b.genome,b.chrom].append(b)
    idx={}
    for k,items in groups.items():
        items.sort()
        idx[k]=[b.cut for b in items]
    for a in sorted(left):
        k=a.genome,a.chrom
        if k not in idx:
            continue
        for b in groups[k][bisect_left(idx[k],a.cut-25):bisect_right(idx[k],a.cut+25)]:
            if min(a.size,b.size)*2>=max(a.size,b.size):
                yield a,b


def trace(cigar,start,target,end,other):
    """Cumulative target and matching counts on the oriented query axis."""
    i,j,m,k=start,target,0,0
    query,ref,exact=[],[],[]
    for run in re.finditer(r'([0-9]+)([=XID])',cigar):
        n=int(run[1])
        op=run[2]
        if n<=0 or run.start()!=k:
            raise ValueError('need valid EQX alignment')
        k=run.end()
        if op!='D':
            query.append(i)
            ref.append((j,op))
            exact.append(m)
            i+=n
        if op!='I':
            j+=n
        if op=='=':
            m+=n
    if (i,j,k)!=(end,other,len(cigar)):
        raise ValueError('inconsistent EQX endpoints')

    def point(x,right=False):
        r=(bisect_left if right else bisect_right)(query,x)-1
        y,op=ref[r]
        return y+(x-query[r] if op!='I' else 0),exact[r]+(x-query[r] if op=='=' else 0)

    def measure(a,b):
        lo,l=point(a)
        hi,h=point(b,True)
        inner=min(l-point(a-100)[1],point(b+100,True)[1]-h)
        outer=min(point(a-200)[1]-point(a-500)[1],point(b+500,True)[1]-point(b+200)[1])
        return lo,hi,h-l,inner,outer
    return measure


def project(path,pairs,first,second):
    requested=defaultdict(list)
    index={}
    for a,b in pairs:
        requested[a.contig].append(a)
    for c,rows in requested.items():
        rows.sort(key=lambda r:r.start)
        index[c]=[r.start for r in rows]
    mapped=defaultdict(list)
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt') as f:
        for line in f:
            c,n,x,y,s,t,m,i,j,_,_,q,*tags=line.rstrip().split('\t')
            n,x,y,m,i,j,q=map(int,(n,x,y,m,i,j,q))
            if (n!=len(first[c]) or m!=len(second[t]) or not 0<=x<y<=n or not 0<=i<j<=m
                    or s not in ('+','-') or not 0<=q<=255):
                raise ValueError('invalid carrier PAF sizes or strand')
            if c not in index or not 35<=q<255 or 'tp:A:P' not in tags:
                continue
            candidates=set(a for a in requested[c][bisect_left(index[c],x+500):bisect_right(index[c],y-500)]
                           if a.end+500<=y)
            if not candidates:
                continue
            cigar=next((z[5:] for z in tags if z.startswith('cg:Z:')),'')
            measure=trace(cigar,x if s=='+' else n-y,i,y if s=='+' else n-x,j)
            for a in candidates:
                lo,hi=(a.start,a.end) if s=='+' else (n-a.end,n-a.start)
                mapped[a].append((t,s,*measure(lo,hi)))
    return mapped


def window(seq,start,end,strand,width):
    if start<width or end+width>len(seq):
        return None
    w=bytes(seq[start-width:end+width])
    if re.search(b'[^ACGT]',w):
        return None
    if strand=='-':
        w=w.translate(COMP)[::-1]
    return w[:width],w[width:-width],w[-width:]


def evidence(pairs,mapped,first,second,controls):
    for a,b in pairs:
        traces=mapped.get(a,[])
        error,match,inner,outer,near,far,mask=999999,0,0,0,999,999,1
        if len(traces)==1:
            chrom,strand,x,y,m,u,v=traces[0]
            if chrom==b.contig and ((a.strand==b.strand)==(strand=='+')):
                error=max(abs(x-b.start),abs(y-b.end))
                match,inner,outer=m,u,v
                if error<=25 and m*2>=max(a.size,b.size) and u>=45 and v>=110:
                    near,far,mask=0,0,0
                    for g,genome in ((a,first),(b,second)):
                        full=window(genome[g.contig],g.start,g.end,g.strand,500)
                        cut=window(controls[g.genome][g.chrom],g.cut,g.cut,'+',500)
                        if not full or not cut:
                            mask=1
                            break
                        for ref,target in [(cut[0][::-1],full[0][::-1]),(cut[2],full[2])]:
                            near=max(near,edit_distance(ref[:120],target[:120]))
                            far=max(far,edit_distance(ref[200:500],target[200:500]))
        yield (a.genome,a.chrom,a.cut,a.last,b.cut,b.last,*a[4:],*b[4:],len(traces),
               error,match,inner,outer,near,far,mask)


def prepare(d,names,paths,paf):
    controls=names[2:]
    left=collect(d/'left.gz',controls)
    right=collect(d/'right.gz',controls)
    pairs=list(pair_candidates(left,right))
    sizes=[(g,left_count,right_count) for g,left_count,right_count in
           ((k,sum(a.genome==k for a in left),sum(b.genome==k for b in right)) for k in controls)]
    write(d/'counts.tsv',['control','left','right'],sizes)
    print('Raw jumps',sizes,'paired',len(pairs),flush=True)
    genomes={k:dict(fasta_records(p)) for k,p in zip(names,paths)}
    first,second=(genomes[g] for g in names[:2])
    mapped=project(paf,pairs,first,second)
    print('Projected',len(mapped),flush=True)
    write(d/'features.tsv',FIELDS,evidence(pairs,mapped,first,second,genomes))
    write(d/'carriers.tsv',['sample'],[(k,) for k in names[:2]])
    return genomes


def parse(row):
    for field in FIELDS:
        if field not in ('control','chrom') and not field.endswith(('_strand','_contig')):
            row[field]=int(row[field])
            if row[field]<0:
                raise ValueError('negative field '+field)
    for side in ('first','second'):
        if row[side+'_strand'] not in ('+','-') or not 28<=width(row,side)<=12000:
            raise ValueError('invalid interval')
    if any(row[s+'_cut']>row[s+'_max'] for s in ('left','right')):
        raise ValueError('unordered cut range')
    return row


def width(r,side):
    return r[side+'_end']-r[side+'_start']


def tier(r):
    a,b=(width(r,k) for k in ('first','second'))
    size=max(a,b)
    shift=max(abs(r['left_cut']-r['right_cut']),r['left_max']-r['left_cut'],
              r['right_max']-r['right_cut'],r['endpoint_error'])
    if r['crossings']!=1:
        return 'NONUNIQUE_OR_UNMAPPED'
    if shift>25 or min(a,b)<0.55*size:
        return 'DISCORDANT'
    if r['matching']<0.5*size or r['inner']<45 or r['outer']<110:
        return 'CARRIER_MISMATCH'
    if r['mask']:
        return 'MASKED'
    if r['near_ed']>52 or r['far_ed']>139:
        return 'CONTROL_MISMATCH'
    if (shift<=12 and min(a,b)>=.72*size and r['matching']>=.65*size and
            r['inner']>=60 and r['outer']>=140 and r['near_ed']<=39 and r['far_ed']<=114):
        return 'STRICT'
    return 'RESCUE'


def components(rows):
    """Merge intervals overlapping in either carrier. Check diameter subsequently."""
    parent=list(range(len(rows)))

    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for h in ('first','second'):
        far=-1
        last=None
        spans=sorted((r[h+'_contig'],r[h+'_start'],r[h+'_end'],i) for i,r in enumerate(rows))
        for c,x,y,i in spans:
            if c!=last or x>=far:
                root=i
                far=y
                last=c
            else:
                parent[find(i)]=find(root)
                far=max(far,y)
    groups=defaultdict(list)
    for i,r in enumerate(rows):
        groups[find(i)].append(r)
    return sorted(groups.values(),key=lambda group:min((r['first_contig'],r['first_start']) for r in group))


def orientation(r):
    return '+' if r['first_strand']==r['second_strand'] else '-'


def reconcile(group):
    if len({r['control'] for r in group})!=len(group):
        return 'COMPETITION'
    if len({(r['first_contig'],r['second_contig'],orientation(r)) for r in group})!=1:
        return 'CONFLICT'
    span=max(max(r[k] for r in group)-min(r[k] for r in group)
             for k in ('first_start','first_end','second_start','second_end'))
    if span>25:
        return 'CONFLICT'
    if len(group)<2:
        return 'SINGLE'
    if span<=12 and sum(tier(r)=='STRICT' for r in group)>=2:
        return 'STRICT'
    return 'RESCUE'


def priority(r):
    return (tier(r)!='STRICT',r['endpoint_error'],abs(r['left_cut']-r['right_cut']),
            r['near_ed'],r['far_ed'],r['control'])


def score(d,out):
    names=[r['sample'] for r in read(d/'carriers.tsv',['sample'])]
    if len(set(names))!=2 or len(names)!=2:
        raise ValueError('need two distinct carriers')
    tally=Counter()
    accepted=[]
    for i,row in enumerate(read(d/'features.tsv',FIELDS),1):
        r=parse(row)
        status=tier(r)
        tally['projection',status]+=1
        if status in ('STRICT','RESCUE'):
            r['row']=i
            accepted.append(r)
    calls,detail,coords=[],[],[]
    for num,group in enumerate(components(accepted),1):
        k=f'G{num:06d}'
        status=reconcile(group)
        controls=','.join(sorted(r['control'] for r in group))
        best=min(group,key=priority)
        tally['locus',status]+=1
        calls.append((k,status,controls,best['row']))
        for r in group:
            detail.append((k,r['row'],r['control'],tier(r),r['chrom'],r['left_cut'],r['right_cut'],
                           r['first_strand'],r['second_strand']))
        if status not in ('STRICT','RESCUE'):
            continue
        for h,name,strand in [('first',names[0],'+'),('second',names[1],orientation(best))]:
            coords.append((k,name,best[h+'_contig'],best[h+'_start'],best[h+'_end'],strand,status,controls))
    write(out/'calls.tsv','locus_id decision controls representative'.split(),calls)
    write(out/'votes.tsv','locus_id row control tier chrom left_cut right_cut first_strand second_strand'.split(),detail)
    write(out/'coords.tsv',COORDS,coords)
    write(out/'summary.tsv',['level','status','n'],[(*k,v) for k,v in sorted(tally.items())])
    print('Locus decisions',dict(Counter(r[1] for r in calls)),flush=True)


def extract(d,genomes):
    data=[]
    for r in read(d/'coords.tsv',COORDS):
        g=r['sample']
        full=window(genomes[g][r['contig']],int(r['start']),int(r['end']),r['strand'],120)
        if not full:
            raise ValueError('incomplete allele at '+r['locus_id'])
        data.append((r['locus_id'],g,g,*(x.decode() for x in full)))
    write(d/'alleles.tsv','locus_id sample group left body right'.split(),data)
    write(d/'digests.tsv','locus_id sample bp sha256'.split(),
          [(k,g,len(b),hashlib.sha256((l+b+r).encode()).hexdigest()) for k,g,_,l,b,r in data])


def argument(value):
    label,sep,path=value.partition('=')
    if not sep or not path or not re.fullmatch('[A-Za-z0-9_.-]+',label) or label=='.':
        raise argparse.ArgumentTypeError('expected distinct NAME=FASTA arguments')
    return label,Path(path)


def launch(args):
    out=args.output
    if args.replay:
        out.mkdir(parents=True)
        for name in ['features.tsv','carriers.tsv','counts.tsv']:
            shutil.copyfile(args.replay/name,out/name)
        score(out,out)
        return
    names,paths=zip(*(args.carrier+args.control))
    if len(set(names))!=len(names) or len({p.resolve() for p in paths})!=len(paths):
        raise ValueError('repeated name or FASTA')
    if not args.scanner:
        root=Path(__file__).resolve().parent
        local=[root/'tevox-discover-scan',root.parent/'build/tevox-discover-scan']
        args.scanner=next((p for p in local if p.is_file()),'tevox-discover-scan')
    out.mkdir(parents=True)
    for idx,side in enumerate(('left','right')):
        with (out/(side+'.gz')).open('wb') as raw, gzip.GzipFile(fileobj=raw,mode='wb',compresslevel=1,mtime=0) as save:
            with subprocess.Popen([args.scanner,paths[idx],*paths[2:]],stdout=subprocess.PIPE) as process:
                shutil.copyfileobj(process.stdout,save)
            if process.returncode:
                raise ValueError('genome scanner failed')
    genomes=prepare(out,names,paths,args.paf)
    score(out,out)
    extract(out,genomes)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--carrier',action='append',type=argument,default=[],help='repeat twice, NAME=FASTA')
    p.add_argument('--control',action='append',type=argument,default=[],help='repeat for each distinct species, NAME=FASTA')
    p.add_argument('--paf',type=Path,help='independent first-to-second EQX PAF, optionally gzipped')
    p.add_argument('--scanner',type=Path,help='path to the C++17 tevox-discover-scan executable')
    p.add_argument('--replay',type=Path,help='recompute decisions from archived features, without sequence extraction')
    p.add_argument('--output',type=Path,required=True,help='new output directory')
    args=p.parse_args()
    if args.replay:
        if args.carrier or args.control or args.paf or args.scanner:
            p.error('use --replay alone with --output')
    elif len(args.carrier)!=2 or len(args.control)<2 or not args.paf:
        p.error('need two --carrier, at least two --control and one --paf')
    try:
        launch(args)
    except (ValueError,OSError,KeyError,TypeError,EOFError,csv.Error) as e:
        p.error(str(e))


if __name__=='__main__':
    main()

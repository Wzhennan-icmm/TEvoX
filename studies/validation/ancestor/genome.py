"""Compare local droAna2 placements with archived whole-genome EQX alignments."""
import argparse
from collections import defaultdict, Counter
import csv
from hashlib import sha256
from pathlib import Path
import re
from statistics import median_low,median


INGROUP = ('dm6','droEre1','droYak2','droSim1','droSec1')
POINT = 'locus_id genome_id contig start end strand'
ALIGN = 'genome_id line_number contig length qstart qend strand target tstart tend mapq primary cigar'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path, header, rows):
    with path.open('x',newline='') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow(header.split())
        table.writerows(rows)


def extract(templates, previous, calls, genomes, output):
    output.mkdir(parents=True,exist_ok=True)
    def select(path):
        rows=[r for r in read(path) if r['genome_id']=='droAna2']
        positions={r['locus_id']:tuple(r[k] for k in POINT.split()+['state']) for r in rows}
        if len(rows)!=len(positions):
            raise ValueError('duplicate endpoint')
        return positions
    prior, full = select(previous),select(calls)
    if not prior.items()<=full.items():
        raise ValueError('previous call lost or changed')
    write(output/'placements.tsv',POINT+' state cohort',
          ((*full[k],'prior' if k in prior else 'new') for k in sorted(full)))
    points=defaultdict(list)
    records=[]
    for path in templates:
        for r in read(path):
            if r['locus_id'] in full and r['mask']=='.' and r['genome_id'] in INGROUP:
                points[r['genome_id'],r['contig']].append((int(r['start']),int(r['end'])))
                records.append([r[k] for k in POINT.split()])
    write(output/'templates.tsv',POINT,records)
    hits,manifest=[],[]
    for g in INGROUP:
        p=genomes/(g+'_droAna2.paf')
        manifest.append((p.name,sha256(p.read_bytes()).hexdigest()))
        with p.open() as stream:
            for i,line in enumerate(stream,1):
                cols=line.rstrip().split('\t')
                c,n,q,r,strand,target,_,t,u=cols[:9]
                if not any(int(q)<a<=b<int(r) for a,b in points.get((g,c),[])):
                    continue
                cigar,=[tag[5:] for tag in cols[12:] if tag.startswith('cg:Z:')]
                hits.append((g,i,c,n,q,r,strand,target,t,u,cols[11],int('tp:A:P' in cols[12:]),cigar))
    write(output/'spanning.tsv',ALIGN,hits)
    write(output/'sources.tsv','file sha256',manifest)


def projection(p, row):
    q,r,a,b,t,u = map(int,(row['qstart'],row['qend'],p['start'],p['end'],row['tstart'],row['tend']))
    if not q<a<=b<r:
        return None
    if row['strand']=='-':
        length=int(row['length'])
        q,r,a,b=length-r,length-q,length-b,length-a
    strand='+' if row['strand']==p['strand'] else '-'
    covered=min(a-q,r-b)
    span=min(r-q,u-t)
    left,right=[],[]
    near=[left,right]
    distal=[0,0]
    pos=0
    for m in re.finditer(r'(\d+)([=XID])',row['cigar']):
        if pos!=m.start():
            raise ValueError('expected EQX CIGAR')
        pos=m.end()
        n,op=int(m[1]),m[2]
        if op=='=':
            for i,(s,e,cut) in enumerate(((a-40,a,a),(b,b+40,b))):
                near[i].extend([t-q+cut]*max(0,min(e,q+n)-max(s,q)))
            for i,(s,e) in enumerate(((a-250,a-100),(b+100,b+250))):
                distal[i]+=max(0,min(e,q+n)-max(s,q))
        if op!='D':
            q+=n
        if op!='I':
            t+=n
    if q!=r or t!=u or pos!=len(row['cigar']):
        raise ValueError('invalid edit trace')
    def cut(data):
        if len(data)<12:
            return None
        center=median_low(data)
        if sum(abs(v-center)<=3 for v in data)*4>=3*len(data):
            return center
    x,y=cut(left),cut(right)
    qualified=(row['primary']=='1' and 40<=int(row['mapq'])<255 and x is not None and y is not None)
    strict=qualified and span>=2000 and covered>=250 and min(distal)>=60
    return (row['target'],strand,x,y,span,covered,len(left),len(right),*distal,int(qualified),int(strict))


def score(data, output):
    output.mkdir(parents=True)
    endpoints={r['locus_id']:r for r in read(data/'placements.tsv')}
    alignments=defaultdict(list)
    for row in read(data/'spanning.tsv'):
        alignments[row['genome_id'],row['contig']].append(row)
    detail=[]
    accepted=defaultdict(list)
    for p in read(data/'templates.tsv'):
        lid=p['locus_id']
        target=endpoints[lid]
        for row in alignments[p['genome_id'],p['contig']]:
            h=projection(p,row)
            if h is None:
                continue
            c,strand,x,y,*_,sensitive,primary=h
            same=c==target['contig'] and strand==target['strand']
            dx=abs(x-int(target['start'])) if same and x is not None else None
            dy=abs(y-int(target['end'])) if same and y is not None else None
            err=max(dx,dy) if dx is not None and dy is not None else None
            outcome='CONFLICT' if err is None or err>50 else 'SUPPORT'
            detail.append((lid,p['genome_id'],row['line_number'],row['mapq'],
                           *('.' if v is None else v for v in (*h,dx,dy)),outcome if sensitive else '.'))
            for mode,keep in [('primary',primary),('sensitivity',sensitive)]:
                if keep:
                    accepted[lid,mode].append((outcome,err,p['genome_id']))
    write(output/'projections.tsv','locus_id genome_id line mapq target strand start end min_span extension '
          'left_near right_near left_distal right_distal sensitive primary delta_start delta_end status',detail)
    counts=Counter(r[0] for r in detail)
    lines,summary=[],[]
    for mode in ['primary','sensitivity']:
        for cohort in ['prior','new','all']:
            totals=Counter()
            errors=[]
            for k,r in sorted(endpoints.items()):
                if r['cohort']!=cohort and cohort!='all':
                    continue
                hits=accepted[k,mode]
                refs={g for _,_,g in hits}
                result='NO_COVERAGE'
                high='.'
                if hits:
                    result='CONFLICT' if any(h[0]=='CONFLICT' for h in hits) else 'SUPPORT'
                    if all(h[1] is not None for h in hits):
                        high=max(h[1] for h in hits)
                    if result=='SUPPORT':
                        errors.append(high)
                        totals['multi']+=len(refs)>=2
                totals[result]+=1
                totals['loci']+=1
                totals['span']+=bool(counts[k])
                if cohort!='all':
                    lines.append((mode,cohort,k,counts[k],len(refs),','.join(sorted(refs)) or '.',high,result))
            summary.append((mode,cohort,*(totals[i] for i in ('loci','span','SUPPORT','NO_COVERAGE','CONFLICT','multi')),
                            errors.count(0),sum(e<=5 for e in errors),median(errors) if errors else '.',
                            max(errors) if errors else '.'))
    write(output/'audit.tsv','mode cohort locus_id spans n_templates genomes max_delta verdict',lines)
    write(output/'summary.tsv','mode cohort loci raw_span supported no_coverage conflict multi_template exact '
          'within_5 median_delta max_delta',summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_subparsers(dest='action',required=True)
    for command,names in [('extract','short long previous calls genomes output'),('score','data output')]:
        sub=action.add_parser(command)
        for name in names.split():
            sub.add_argument(name,type=Path)
    args=parser.parse_args()
    if args.action=='extract':
        extract([args.short,args.long],args.previous,args.calls,args.genomes,args.output)
    else:
        score(args.data,args.output)

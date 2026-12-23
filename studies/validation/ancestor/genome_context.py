"""Exploratory coarse brackets. These do not establish breakpoint positions."""
from collections import defaultdict, Counter
from pathlib import Path
import sys
from statistics import median

from genome import read, write, INGROUP


def nearby(data, genomes):
    templates=defaultdict(list)
    for r in read(data/'templates.tsv'):
        templates[r['genome_id'],r['contig']].append(r)
    rows=[]
    for g in INGROUP:
        with (genomes/(g+'_droAna2.paf')).open() as f:
            for n,line in enumerate(f,1):
                h=line.rstrip().split('\t')
                if int(h[11]) not in range(40,255) or 'tp:A:P' not in h[12:]:
                    continue
                x,y,s,e=map(int,(h[2],h[3],h[7],h[8]))
                if min(y-x,e-s)<500:
                    continue
                if any(0<=int(p['start'])-y<=100000 or 0<=x-int(p['end'])<=100000
                       for p in templates.get((g,h[0]),())):
                    rows.append((g,n,h[0],x,y,h[4],h[5],s,e,h[11]))
    write(data/'nearby.tsv','genome_id line contig q0 q1 strand target t0 t1 mapq',rows)


def bracket(template, anchors):
    a,b=int(template['start']),int(template['end'])
    picks=[]
    for side in ('left','right'):
        candidates=[]
        for h in anchors:
            d=a-int(h['q1']) if side=='left' else int(h['q0'])-b
            if 0<=d<=100000:
                candidates.append((d,h))
        candidates.sort(key=lambda x:x[0])
        if not candidates:
            return 'MISSING',None
        if len(candidates)>1 and candidates[0][0]==candidates[1][0]:
            return 'AMBIGUOUS',None
        picks.append(candidates[0][1])
    left,right=picks
    if left['target']!=right['target'] or left['strand']!=right['strand']:
        return 'REARRANGED',None
    reverse=left['strand']=='-'
    q0,q1=int(left['q1']),int(right['q0'])
    t0,t1=int(left['t0' if reverse else 't1']),int(right['t1' if reverse else 't0'])
    size=q1-q0
    width=abs(t1-t0)
    if size<=0 or width<=0 or (t0>t1)!=reverse or abs(width-size)>max(2000,.3*size):
        return 'GEOMETRY',None
    strand='+' if template['strand']==left['strand'] else '-'
    lo,hi=sorted((t0,t1))
    px,py=sorted(round(t0+(t1-t0)*(coord-q0)/size) for coord in (a,b))
    return 'USABLE',(left['line'],right['line'],left['target'],strand,lo,hi,px,py)


def evaluate(data,out):
    out.mkdir(parents=True)
    targets={r['locus_id']:r for r in read(data/'placements.tsv')}
    index=defaultdict(list)
    for row in read(data/'nearby.tsv'):
        index[row['genome_id'],row['contig']].append(row)
    hits=defaultdict(list)
    details=[]
    for p in read(data/'templates.tsv'):
        k,g=p['locus_id'],p['genome_id']
        reason,info=bracket(p,index[g,p['contig']])
        if info is None:
            details.append((k,g,reason,*(['.']*10)))
            continue
        t=targets[k]
        _,_,c,strand,lo,hi,x,y=info
        same=t['contig']==c and t['strand']==strand
        a,b=int(t['start']),int(t['end'])
        decision='INSIDE' if same and lo<=a<=b<=hi else 'CONFLICT'
        difference=max(abs(a-x),abs(b-y)) if same else '.'
        hits[k].append((decision,hi-lo,difference))
        details.append((k,g,reason,*info,decision,difference))
    write(out/'anchors.tsv','locus_id genome_id status left_line right_line target strand left right '
          'interpolated_start interpolated_end decision interpolation_delta',details)
    records,summary=[],[]
    for cohort in ['prior','new','all']:
        numbers=Counter()
        widths,offsets=[],[]
        for k in sorted(targets):
            if cohort!='all' and targets[k]['cohort']!=cohort:
                continue
            evidence=hits[k]
            verdict='UNAVAILABLE'
            if evidence:
                verdict='CONFLICT' if any(h[0]=='CONFLICT' for h in evidence) else 'INSIDE'
            width=offset='.'
            if verdict=='INSIDE':
                width=max(h[1] for h in evidence)
                offset=max(h[2] for h in evidence)
                widths.append(width)
                offsets.append(offset)
                numbers['multiple']+=len(evidence)>=2
            numbers['loci']+=1
            numbers[verdict]+=1
            if cohort!='all':
                records.append((cohort,k,len(evidence),verdict,width,offset))
        summary.append((cohort,*(numbers[f] for f in ('loci','INSIDE','UNAVAILABLE','CONFLICT','multiple')),
                        median(widths) if widths else '.',median(offsets) if offsets else '.',
                        max(offsets) if offsets else '.'))
    write(out/'regions.tsv','cohort locus_id brackets verdict max_width max_interpolation_delta',records)
    write(out/'summary.tsv','cohort loci inside unavailable conflict multi_template median_width '
          'median_interpolation_delta max_interpolation_delta',summary)


if __name__=='__main__':
    if sys.argv[1]=='extract':
        nearby(*map(Path,sys.argv[2:]))
    elif sys.argv[1]=='score':
        evaluate(*map(Path,sys.argv[2:]))
    else:
        raise ValueError('expected extract or score')

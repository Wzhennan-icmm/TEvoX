"""Post hoc read contrast using GCF differences from the droYak2 primary chromosome."""
from collections import defaultdict
from itertools import combinations
from fractions import Fraction
from pathlib import Path
import sys
import csv

from host_score import read,write,project,WIDTH
import tevox_reads as tr

FOCUS=('F0023','F0024')
YAK='droYak2'


def freeze(archive,d):
    src=archive/'reads/SRR12277927'
    records={}
    strands=defaultdict(set)
    gaps={r['query']:r for r in read(src/'disagreements.tsv') if r['id'] in FOCUS}
    for f in ('representatives','alignments'):
        for r in read(src/(f+'.tsv')):
            if r['id'] not in FOCUS:continue
            if f=='alignments':
                if r['result'] in {'LONG','OPPOSING_LENGTH'}:
                    strands[r['id'],r['molecule']].add(r['strand'])
                if r['result']!='OPPOSING_LENGTH':continue
            key=r['query'],r['start'],r['end'],r['strand']
            if key in records:raise ValueError('duplicate record')
            records[key]=r
    rows=[]
    group=set()
    for r in read(src/'map.tsv.gz'):
        key=r['query'],r['tstart'],r['tend'],r['strand']
        if key not in records:continue
        selected=records.pop(key)
        gap=gaps.pop(r['query'],{})
        if selected['molecule'] in group:raise ValueError('non-independent record')
        group.add(selected['molecule'])
        rows.append([selected['id'],selected['molecule'],selected['result'],
                     len(strands[selected['id'],selected['molecule']]),gap.get('position','.'),gap.get('size','.'),*[r[t] for t in tr.ALIGN]])
    if gaps or records:raise ValueError('missing selected PAF record')
    write(d/'spots.tsv.gz',['id','group','result','strands','gap_start','gap_size',*tr.ALIGN],rows)


def contiguous(d,i,r):
    return i in d and all(j in d and d[j][0]-j==d[i][0]-i for j in range(i-r,i+r+1))


def marker_set(d,center):
    markers=[]
    for side,a,b in [('L',WIDTH-2000,WIDTH-30),('R',WIDTH+30,WIDTH+2000)]:
        for i in range(a,b):
            if not contiguous(d,i,3):continue
            if not all(d[j][1] for j in range(i-3,i+4) if i!=j):continue
            pos=center[side]+i-WIDTH
            markers.append((side,pos,not d[i][1]))
    return markers


def contrast(records):
    n=len(records)
    m=sum(x[0]=='OPPOSING_LENGTH' for x in records)
    if not 0<m<n:raise ValueError('both classes required')
    total=sum(x[1] for x in records)
    observed=sum(x[1] for x in records if x[0]=='OPPOSING_LENGTH')
    tail=trials=0
    for idx in combinations(range(n),m):
        tail+=int(sum(records[i][1] for i in idx)>=observed)
        trials+=1
    return [n-m,m,float((total-observed)/(n-m)),float(observed/m),tail,trials]


def compare(src,out):
    sites={r['id']:r for r in read(src/'sites.tsv')}
    maps={r['query'][:5]:r for r in read(src/'maps.tsv.gz') if r['assembly']==YAK and
          r['query'].endswith('J') and r['contig']=='chr3R' and int(r['mapq'])>=30}
    alt_long={r['query'][:5]:r for r in read(src/'maps.tsv.gz') if
              r['assembly']=='GCA_047112585.1' and r['query'].endswith('N') and int(r['mapq'])>=30}
    data=[]
    stats=[]
    checks=[]
    variants=[]
    for k in FOCUS:
        s=sites[k]
        a,b=int(s['left']),int(s['right'])
        marker=marker_set(project(maps[k]),{'L':a,'R':b})
        long_path=project(alt_long[k])
        agree=set()
        for side,pos,var in marker:
            i=pos-a+WIDTH
            if contiguous(long_path,i,3) and long_path[i][1]:
                agree.add(pos)
            if var:variants.append([k,side,pos,int(pos in agree)])
        series=defaultdict(list)
        for r in read(src/'spots.tsv.gz'):
            if r['id']!=k:continue
            if r['contig']!=s['contig'] or tr.score(r,a,b)[-1]!=r['result']:
                raise ValueError('mismatched placement')
            hits=tr.project(r,a-2000,b+2000)
            calls=[(side,variant,not hits[pos][1]) for side,pos,variant in marker if contiguous(hits,pos,1)]
            error={}
            metrics=[]
            for side in ('L','R'):
                values=[]
                for mismatch in (True,False):
                    vals=[int(x) for t,m,x in calls if t==side and m==mismatch]
                    metrics.extend([sum(vals),len(vals)])
                    values.append(Fraction(sum(vals),len(vals)) if vals else None)
                if None not in values:error[side]=values[0]-values[1]
            shift='.'
            if r['result']=='OPPOSING_LENGTH':
                shift=int(int(r['gap_size'])==b-a and
                          -int(s['shift_left'])<=int(r['gap_start'])-a<=int(s['shift_right']))
            adj=sum(error.values())/len(error) if error else None
            if adj is not None:
                series['legacy'].append((r['result'],adj))
                if int(r['strands'])==1:
                    series['one_orientation'].append((r['result'],adj))
                    for side,x in error.items():
                        series[side].append((r['result'],x))
                    if len(error)==2:series['require_both'].append((r['result'],adj))
                    matched=[]
                    for branch in ('L','R'):
                        x=[int(not hits[p][1]) for t,p,m in marker
                           if t==branch and m and p in agree and contiguous(hits,p,1)]
                        ref=[int(e) for t,m,e in calls if t==branch and not m]
                        if x and ref:matched.append(Fraction(sum(x),len(x))-Fraction(sum(ref),len(ref)))
                    if matched:series['long_agreement'].append((r['result'],sum(matched)/len(matched)))
            data.append([k,r['query'],r['result'],r['strand'],r['strands'],shift,*metrics,
                         len(error),float(adj) if adj is not None else '.'])
        stats.append([k,*(sum(m and s==side for s,p,m in marker) for side in ('L','R')),
                      *contrast(series['one_orientation'])])
        for subset,values in series.items():
            checks.append([k,subset,*contrast(values)])
    write(out/'sensitivity.tsv',('id subset n_long n_opposed mean_long mean_opposed '
          'permutations_ge permutations').split(),checks)
    write(out/'markers.tsv','id side position gca_matches_gcf'.split(),variants)
    write(out/'read_contrast.tsv',('id query state strand n_directions deletion_equivalent L_alt_X L_alt_n '
           'L_shared_X L_shared_n R_alt_X R_alt_n R_shared_X R_shared_n sides corrected').split(),data)
    write(out/'contrast.tsv',('id left_sites right_sites n_long n_opposed mean_long mean_opposed '
          'permutations_ge permutations').split(),stats)


if __name__=='__main__':
    csv.field_size_limit(8*1024*1024)
    {'freeze':freeze,'compare':compare}[sys.argv[1]](*map(Path,sys.argv[2:]))

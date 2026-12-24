"""Diagnostic copy comparison, no species-level presence or absence calls."""
from collections import defaultdict
from pathlib import Path
import gzip
import sys

from testsites_live import FIELDS
from testsites_score import project, count
from copies_measure import read, write, assembly, fasta_records

LOCAL='key left_standalone right_standalone left_extension right_extension aligned identical'.split()
LONG=('probe contig start end strand mapq paired matches span left100 right100 '
      'left12 right12 tsd_match continuous native_cut internal_matches decision').split()


def classify(r):
    d=project(r)
    full=r['query']=='full'
    a,b=676,890 if full else 676
    if min(d)>a-100 or max(d)<b+99:
        return None
    p,q=count(d,a-100,a),count(d,b,b+100)
    l,h=count(d,a-12,a),count(d,b,b+12)
    tsd=count(d,674,676)
    if full:
        tsd+=count(d,888,890)
    continuous=all(i in d and d[i][0]==d[a][0]+i-a for i in range(a-12,b+12)) if a in d else False
    native=abs(d[a][0]) if continuous else -1
    m=count(d,a,b)
    state='UNRESOLVED'
    if (len(d)>=3000 and 10*int(r['matches'])>=7*int(r['span']) and min(p,q)>=75 and
            min(l,h)>=8 and continuous and tsd==(4 if full else 2)):
        if not full:
            state='SHORT_LIKE'
        elif m*10>=9*(b-a):
            state='LONG_LIKE'
    return [r['query'],r['contig'],r['tstart'],r['tend'],r['strand'],r['mapq'],len(d),
            r['matches'],r['span'],p,q,l,h,tsd,int(continuous),native,m,state]


def run(src,out,base=None):
    out.mkdir(exist_ok=True,parents=True)
    sites=list(read(src/'sites.tsv'))
    if len(sites)!=15 or len({s['key'] for s in sites})!=15:
        raise ValueError('expected 15 sites')
    local=defaultdict(list)
    for r in read(src/'local.tsv'):
        local[r['query']].append(r)
    loc=[]
    for s in sites:
        k=s['key']
        r=max(local[k+'W'],key=lambda r:float(r['bits']))
        if r['strand']!='+' or int(r['rstart'])>674 or int(r['rend'])<890:
            raise ValueError('unexpected best hit')
        l=1000-int(r['start'])
        h=int(r['end'])-1000-int(s['end'])+int(s['start'])
        loc.append([k,len(local[k+'L']),len(local[k+'R']),l,h,r['aligned'],r['identical']])
    write(out/'flanks.tsv',LOCAL,loc)
    rows=[]
    with gzip.open(src/'pao.paf.gz','rt') as f:
        for line in f:
            r=dict(zip(FIELDS,line.split(),strict=True))
            if int(r['qstart'])>576 or int(r['qend'])<776:
                continue
            x=classify(r)
            if x is not None:
                rows.append(x)
    # Check that mismatch columns in the central tract are called bases.
    candidates=defaultdict(list)
    for x in rows:
        if x[-1]=='UNRESOLVED':
            continue
        start=x[-3]-12
        end=x[-3]+12
        if x[0]=='full':
            if x[4]=='+':
                end+=214
            else:
                start-=214
        candidates[x[1]].append((start,end))
    if base:
        ambiguous={}
        for c,seq in fasta_records(assembly(base,'GCF_016746365.2')):
            for a,b in candidates.get(c,[]):
                ambiguous[c,a,b]=sum(x not in b'ACGT' for x in seq[a:b])
    else:
        ambiguous={(r['contig'],int(r['start']),int(r['end'])):int(r['ambiguous'])
                   for r in read(src/'quality.tsv')}
    if sorted(ambiguous)!=sorted((c,a,b) for c in candidates for a,b in candidates[c]) or any(ambiguous.values()):
        raise ValueError('missing or gapped central observation')
    write(out/'quality.tsv','contig start end ambiguous'.split(),
          [[*key,ambiguous[key]] for key in sorted(ambiguous)])
    write(out/'long.tsv',LONG,rows)
    unique=defaultdict(set)
    for x in rows:
        if x[-1]=='UNRESOLVED':
            continue
        unique[x[-1]].add((x[1],x[-3]))
    if unique['SHORT_LIKE'] & unique['LONG_LIKE']:
        raise ValueError('conflicting calls')
    for a,b in unique['SHORT_LIKE'] | unique['LONG_LIKE']:
        if any(s['contig']==a and int(s['start'])-1000<=b<int(s['end'])+1000 for s in sites):
            raise ValueError('reused nomination')
    write(out/'summary.tsv',('sites wing_hits max_left max_right both_50 '
          'long_positions short_positions short_contigs').split(),
          [[len(loc),sum(x[1]+x[2] for x in loc),max(x[3] for x in loc),max(x[4] for x in loc),
            sum(min(x[3:5])>=50 for x in loc),len(unique['LONG_LIKE']),len(unique['SHORT_LIKE']),
            len({x[0] for x in unique['SHORT_LIKE']})]])


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

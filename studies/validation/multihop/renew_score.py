"""Check projected chromosome leads with two native and two joined queries per target."""
from collections import defaultdict, Counter
from pathlib import Path
import csv
import gzip
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_locate as loc
from tevox_joint import write

NONCARRIERS = ['dm6','droSim1','droSec1']


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def location(row):
    return row['contig'],row['strand']


def single(hits):
    usable = [h for h in hits if h['primary'] and 40<=h['mapq']<255]
    if not usable:
        return ('LOW_MAPQ' if hits else 'NO_SPAN'),None
    if len(usable)>1:
        return 'COMPETITION',None
    best=usable[0]
    if best['start'] is None or best['end'] is None:
        return 'NO_CUT',None
    if any(location(h)!=location(best) or any(h[k] is None or abs(h[k]-best[k])>25
           for k in ('start','end')) for h in hits):
        return 'COMPETITION',None
    gap=best['end']-best['start']
    if best['state']=='F':
        return 'RETAINED',best
    if abs(gap)<=15 and (best['native']=='F' or best['near_gap']<=15):
        return 'JOIN',best
    return 'OTHER',best


def judge(calls):
    states=[s for s,h in calls]
    active=[h for s,h in calls if h]
    joins=[h for s,h in calls if s=='JOIN']
    if 'COMPETITION' in states or len({location(h) for h in active})>1:
        return 'COMPETITION'
    if 'RETAINED' in states:
        return 'DISCORDANT' if joins else 'RETAINED'
    if 'OTHER' in states:
        return 'OTHER'
    if len(joins)<2 or {q['native'] for q in joins}=={'F'}:
        return 'INSUFFICIENT'
    if any(max(q[k] for q in joins)-min(q[k] for q in joins)>25 for k in ('start','end')):
        return 'OFFSET'
    # First two queries are constructed by deleting the annotated/projected interval.
    return 'PAIRED' if states[:2]==['JOIN','JOIN'] else 'INSUFFICIENT'


def run(d,out):
    out.mkdir(parents=True)
    leads=read(d/'both.tsv')
    rows=read(d/'pairs.tsv')
    if len(leads)+1!=len(rows) or rows[-1]['locus_id']!='TEL122331':
        raise ValueError('incomplete chromosome leads')
    widths={}
    for r,h in zip(rows,leads+[dict(species='yakuba',end=1307,start=0,x=0,y=1315)]):
        a,b=int(h['end'])-int(h['start']),int(h['y'])-int(h['x'])
        if h['species']=='erecta':
            a,b=b,a
        widths[r['left_id']],widths[r['right_id']]=a,b
    sizes={r['locus_id']:(widths[r['left_id']]+widths[r['right_id']])/2 for r in rows}
    veto=set()
    for dust in ('yes','no'):
        with (d/f'dual.{dust}.tsv').open() as f:
            for h in csv.reader(f,delimiter='\t'):
                if float(h[8])<=1e-8 and float(h[9])>=85 and int(h[4])-int(h[3])+1>=.7*int(h[2]):
                    veto.add(h[0].split('.')[0])
    table=read(d/'leads'/'pairs.tsv')
    assert [r['locus_id'] for r in rows]==[r['locus_id'] for r in table]
    status=defaultdict(dict)
    joined=defaultdict(dict)
    detail=[]
    for target in NONCARRIERS:
        by=defaultdict(list)
        for mode in ['joined','full']:
            with gzip.open(d/f'{target}.{mode}.paf.gz','rt') as f:
                for p in csv.reader(f,delimiter='\t'):
                    h=loc.trace(p,widths[p[0]] if mode=='full' else 0,sizes[p[0].split('.')[0]],1000)
                    if h:
                        by[mode,p[0]].append(h)
        for r in rows:
            k=r['locus_id']
            calls=[]
            for mode in ['joined','full']:
                for g in [r['left_id'],r['right_id']]:
                    code,h=single(by[mode,g])
                    calls.append((code,h))
                    detail.append((k,target,mode,g,code,*((h['contig'],h['strand'],h['start'],h['end'])
                                                          if h else ['.']*4)))
            status[k][target]=judge(calls)
            joined[k][target]=judge(calls[:2])
        print(target,Counter(v[target] for v in status.values()))
    write(out/'audit.tsv','locus_id target mode query decision contig strand start end'.split(),detail)
    diagnostics=[]
    for k in status:
        for target in NONCARRIERS:
            if joined[k][target]=='PAIRED':
                diagnostics.append((k,target,status[k][target]))
    write(out/'paired.tsv', ['locus_id','genome_id','with_full_query'],diagnostics)
    final=[]
    for r in table:
        k=r['locus_id']
        states=[status[k][g] for g in NONCARRIERS]
        verdict=('DIAGNOSTIC' if k=='TEL122331' else 'DUAL_MATCH' if k in veto else
                 'NO_FAMILY' if r['status']!='REVIEW' else 'OTHER_CARRIER' if 'RETAINED' in states
                 or 'DISCORDANT' in states else 'FEW_JOINS' if states.count('PAIRED')<2 else 'FOLLOW_UP')
        final.append((k,r['status'],r['top_reference'],int(k in veto),*states,verdict))
    write(out/'decisions.tsv',['locus_id','homology','reference','historical_match',*NONCARRIERS,'status'],final)
    print('joint results',Counter(v[-1] for v in final))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

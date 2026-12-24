"""Evaluate short exact or one-substitution fragments against a matched local background."""
from collections import defaultdict
import csv
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def indexed(path):
    data = {}
    for r in read(path):
        if r['query'] in data:
            raise ValueError('duplicate query in '+str(path))
        data[r['query']]=r
    return data


def overlap(a,b):
    return (a['reference']==b['reference'] and a['strand']==b['strand'] and
            min(a['end'],b['end'])-max(a['start'],b['start']) >= 12)


def text(values):
    return ','.join(sorted(set(values))) or '.'


def run(src,dest):
    dest.mkdir(exist_ok=True)
    queries=indexed(src/'queries.tsv')
    scores=indexed(src/'maxima.tsv')
    if queries.keys()!=scores.keys():
        raise ValueError('incomplete query scores')
    loci=defaultdict(list)
    segments=defaultdict(list)
    for h in read(src/'hits.tsv'):
        q=h['query']
        for key in ('query_start','start','end','mismatch','score','excluded'):
            h[key]=int(h[key])
        size=h['end']-h['start']
        if (size<16 or h['mismatch'] not in (0,1) or h['score']!=size-2*h['mismatch']
                or h['strand'] not in ('+','-') or h['excluded'] not in (0,1)
                or h['start']<0 or not 0<=h['query_start']<=int(queries[q]['length'])-size
                or queries[q]['role']=='background'):
            raise ValueError('invalid fragment')
        segments[q].append(h)
    for q,r in queries.items():
        loci[r['locus_id']].append(q)
        if r['role']!='background':
            for veto,key in enumerate(('best','excluded_best')):
                if int(scores[q][key])!=max((h['score'] for h in segments[q] if h['excluded']==veto),default=0):
                    raise ValueError('inconsistent maximum on '+q)
    if len(loci)!=17:
        raise ValueError('incomplete panel')
    with (dest/'scores.tsv').open('w') as out:
        print('locus_id length n_background best excluded_best ge p_local p_adjusted best_references '
              'references independent_groups support decision'.replace(' ','\t'), file=out)
        for k,ids in sorted(loci.items()):
            target,=[q for q in ids if queries[q]['role']=='target']
            n=int(queries[target]['length'])
            if target!=k+'_dm6':
                raise ValueError('wrong pivot')
            controls=[q for q in ids if queries[q]['role']=='background']
            if len(controls)>400 or any(int(queries[q]['length'])!=n for q in controls):
                raise ValueError('background mismatch')
            score=int(scores[target]['best'])
            veto=int(scores[target]['excluded_best'])
            ge=sum(int(scores[q]['best'])>=score for q in controls)
            p=(ge+1)/(len(controls)+1)
            adjusted=min(1,p*17)
            best=[r for r in segments[target] if not r['excluded'] and r['score']==score]
            references={r['reference'] for r in best}
            support={q for q in ids if queries[q]['role']=='carrier' and
                     queries[q]['group']!=queries[target]['group'] and
                     any(overlap(a,b) for a in best for b in segments[q] if not b['excluded'])}
            groups={queries[q]['group'] for q in support}
            if not score:
                decision='NO_HIT'
            elif adjusted>0.05:
                decision='BACKGROUND'
            elif len(references)!=1:
                decision='TIE'
            elif veto>=score:
                decision='EXCLUDED'
            elif not support:
                decision='NO_CORROBORATION'
            else:
                decision='REVIEW'
            print(k,n,len(controls),score,veto,ge,f'{p:.7f}',f'{adjusted:.7f}',len(references),
                  text(references),text(groups),text(queries[q]['sample'] for q in support),
                  decision,sep='\t',file=out)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

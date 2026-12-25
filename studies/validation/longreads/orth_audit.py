"""Inspect arm-tip continuity, preserving baseline projections and family status."""
from collections import defaultdict
from pathlib import Path
import sys
from orth_extra import read,write,PAIR,W,TAGS
from orth_project import qualified


def terminal(hits,prefix,arm,expected):
    if prefix+arm not in hits:return 0
    d=hits[prefix+arm][2]
    indices=range(W-12,W) if arm=='L' else range(12)
    cut=W if arm=='L' else 0
    return sum(i in d and d[i][0]==expected+i-cut for i in indices)


def snapshot(src,d):
    selected={r['locus_id'] for r in read(d/'family_sites.tsv')}
    rows=[r for r in read(src/'review.tsv') if r['id'] in selected]
    if selected!={r['id'] for r in rows}:raise ValueError('wrong family panel')
    cols='id assembly contig start end component status'.split()
    write(d/'family_check.tsv',cols,([r[c] for c in cols] for r in rows))


def score(d,out):
    events={r['family_key']:r for r in read(out/'events.tsv')}
    bg={r['id']:r for r in read(d/'family_check.tsv')}
    meta={r['locus_id']:r for r in read(d/'family_sites.tsv')}
    if bg.keys()!=meta.keys():raise ValueError('family set differs')
    for k,r in meta.items():
        b=bg[k]
        if ((b['assembly'],b['contig'],int(b['start'])-1,int(b['end'])+1)!=
            (r['assembly'].split('.')[0],r['contig'],int(r['first']),int(r['second']))):
            raise ValueError('family coordinates differ')
    pos={(r['locus_id'],r['assembly']):r for r in read(out/'extra.tsv')}
    checks=defaultdict(list)
    for r in read(out/'verified.tsv'):
        if r['locus_id'] in meta and r['result'] in ('SHORT','LONG','WITHIN_LONG','WORD_CHANGED'):
            checks[r['assembly']].append(r)
    reverse={t:qualified(d/('reverse_'+t+'.tsv.gz')) for t in PAIR}
    rows=[]
    tally=defaultdict(set)
    for t in TAGS:
        fw=qualified(d/('extra_'+t+'.tsv.gz'))
        for r in checks[t]:
            k=r['locus_id']
            m=meta[k]
            x=pos[k,t]
            q,u=int(x['start']),int(x['end'])
            a,b=(q,u) if x['strand']=='+' else (-u,-q)
            rev=reverse[m['assembly']]
            prefix=k+'_'+t+'_'
            n=[terminal(fw,k,'L',a),terminal(fw,k,'R',b),
               terminal(rev,prefix,'L',int(m['first'])),terminal(rev,prefix,'R',int(m['second']))]
            rows.append([k,t,r['result'],*n,int(min(n)==12)])
            if min(n)==12 and r['result'] in ('SHORT','LONG'):
                species='yakuba' if t in (PAIR[0],'GCA_047112585.1') else 'erecta' if t.startswith(('GCF','GCA')) else t
                tally[k,r['result']].add(species)
    write(out/'four_arms.tsv','id target baseline forward_L forward_R reverse_L reverse_R exact'.split(),rows)
    results=[]
    for k,r in sorted(events.items()):
        b=bg[k]
        shorts=tally[k,'SHORT']
        passing=(r['background']=='NO_PANEL_CONFLICT' and b['status']=='REVIEW')
        results.append([k,r['representative'],r['source'],b['component'],b['status'],r['background'],
                        r['short_species'],','.join(sorted(shorts)) or '.',r['long_species'],
                        ','.join(sorted(tally[k,'LONG'])) or '.',int(passing and len(shorts)>=2)])
    write(out/'audit.tsv',('id representative source component family_status background short_species '
                 'exact_short long_species exact_long two_short_review').split(),results)


if __name__=='__main__':
    {'score':score,'snapshot':snapshot}[sys.argv[1]](*map(Path,sys.argv[2:]))

"""Return statistics and pairwise host-background checks. No character calls."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
from orth_map import read,write,W,PRIMARY,GCF,TARGETS
from orth_reverse import source
from orth_project import qualified
from orth_extra import PAIR,TAGS
from testsites_score import near, count


def background(src,out):
    sites=[r for r in read(src/'family_sites.tsv')]
    key={(r['contig'],r['first'],r['second']):r['locus_id'] for r in sites if r['assembly']==GCF}
    known={key[r['contig'],r['first'],r['second']]:r for r in read(src/'sites.tsv')}
    wings=defaultdict(lambda:defaultdict(set))
    strong=defaultdict(set)
    paired=defaultdict(set)
    adjacent=defaultdict(set)
    for r in read(src/'host.tsv.gz'):
        a,b=r['query'],r['subject']
        n,m=int(r['length']),int(r['matches'])
        if n<100 or m*5<n*4:continue
        first,last=sorted((int(r['sfirst']),int(r['slast'])))
        l=1499-int(r['qlast']) if a[-1]=='L' else int(r['qfirst'])-1
        h=1499-last if b[-1]=='L' else first-1
        for x,y,p in ((a,b,l),(b,a,h)):
            k,t=x[:-1],y[:-1]
            if n>=500:strong[k].add(t)
            if p<=64:wings[k][x[-1]].add(t)
    results=[]
    for r in sites:
        k=r['locus_id']
        for other in sites:
            t=other['locus_id']
            if k==t:continue
            if (r['assembly']==other['assembly'] and r['contig']==other['contig']
                    and max(int(r['first'])-int(other['second']),int(other['first'])-int(r['second']))<=50000):
                adjacent[k].add(t)
            if all(t in wings[k][a] and k in wings[t][a] for a in 'LR'):paired[k].add(t)
        s=known.get(k,{})
        blocked=strong[k] or wings[k]['L'] or wings[k]['R'] or adjacent[k]
        status=('EXON' if s.get('status')=='REMOVE' else 'NO_WORD' if r['valid']=='0' else
                'BACKGROUND_CONFLICT' if blocked else 'NO_PANEL_CONFLICT')
        ids=[','.join(sorted(x)) or '.' for x in
             (adjacent[k],strong[k],wings[k]['L'],wings[k]['R'],paired[k])]
        results.append([k,s.get('locus_id','.'),r['assembly'],*ids,status])
    write(out/'background.tsv',('id representative source within50kb shared500 '
          'left_near right_near both_near screen').split(),results)
    return {r[0]:r for r in results}


def returned(k,t,arm,meta,hits):
    hit=hits.get(k+'_'+t+'_'+arm)
    if not hit or hit[:2]!=(meta['contig'],'+'):return None
    left=arm=='L'
    cut=W if left else 0
    pos=near(hit[2],cut,left)
    if pos is None:return None
    return pos-int(meta['first' if left else 'second'])


def run(src,out):
    bg=background(src,out)
    mapping={r[1]:k for k,r in bg.items() if r[1]!='.'}
    meta=source(src)
    observed={(r['locus_id'],r['assembly']):r for r in read(src/'quality.tsv')}
    rev={t:qualified(src/('reverse_'+t+'.tsv.gz')) for t in PAIR}
    rows=[]
    passed=defaultdict(set)
    for file in ('coordinates.tsv','extra.tsv'):
        for row in read(out/file):
            k,t=row['locus_id'],row['assembly']
            m=meta[k]
            f=mapping.get(k,k)
            scope=m['assembly']
            result=row['allele']
            l=r=None
            if result in ('LONG','SHORT'):
                y=observed.pop((k,t))
                if any(row[a]!=y[a] for a in ('start','end')) or y['source']!=scope:
                    raise ValueError('projection mismatch')
                l,r=[returned(k,t,arm,m,rev[scope]) for arm in 'LR']
                if y['valid']!='1':result='GAP'
                elif row['raw_arm_hits']!='2':result='NO_ARMS'
                elif row['proximal_arms']!='2':result='CLIPPED'
                elif l is None or r is None or max(abs(l),abs(r))>8:result='NO_RETURN'
                elif row['same_pair']!='1':result='WORD_CHANGED'
                elif t==scope:result='SELF'
                elif PRIMARY.get(t,t)==PRIMARY.get(scope,scope):result='WITHIN_'+result
                elif k.startswith('F'):passed[k,result].add(PRIMARY.get(t,t))
            rows.append([k,t,f,scope,row['allele'],row['same_pair'],
                         l if l is not None else '.',r if r is not None else '.',result])
    if observed:raise ValueError('extra quality records')
    write(out/'verified.tsv','locus_id assembly family_key source span word left_error right_error result'.split(),rows)
    events=[]
    for k,row in sorted(bg.items()):
        events.append([k,row[1],row[2],row[-1],
            *[','.join(sorted(passed[k,state])) or '.' for state in ('SHORT','LONG')]])
    write(out/'events.tsv','family_key representative source background short_species long_species'.split(),events)
    for table in ('coordinates.tsv','extra.tsv'):
        scopes=TARGETS if table=='coordinates.tsv' else TAGS
        counts=Counter((r[1],r[-1]) for r in rows if r[0].startswith('S' if table=='coordinates.tsv' else 'F'))
        cols=sorted({v for k,v in counts})
        write(out/('summary_'+table),['assembly']+cols,([t,*(counts[t,c] for c in cols)] for t in scopes))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

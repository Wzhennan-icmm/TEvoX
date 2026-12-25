"""Post hoc diagnostic of Pao spacing. Not an empty site or orthology call."""
from collections import defaultdict,Counter
from pao_live import read,write,Path,sys,classify,project


def probe(d,gap):
    i=next((i for i in range(673-gap,664-gap,-1) if i in d),None)
    j=next((j for j in range(676+gap,685+gap) if j in d),None)
    if i is None or j is None:return None
    return d[j][0]-d[i][0]-(j-i)+2


def score(src,out):
    rows=[]
    summary=[]
    stats=defaultdict(Counter)
    def key(r):
        return tuple(r[c] for c in ('target','contig','strand','tstart','tend'))
    full={key(r) for r in read(src/'centers.tsv.gz') if r['query']=='full' and
          classify(r)[-1]=='LONG_LIKE'}
    for r in read(src/'centers.tsv.gz'):
        if r['query']!='short':continue
        d=project(r)
        if len(d)<3000 or 10*int(r['matches'])<7*int(r['span']):continue
        def matches(start):return sum(i in d and d[i][1] for i in range(start,start+400))
        left,right=matches(174),matches(776)
        if min(left,right)<300:continue
        gaps=[probe(d,n) for n in (0,24,48)]
        if any(g is None for g in gaps):result='NO_TIPS'
        elif all(abs(g-2)<=12 for g in gaps):result='SHORT_SPAN'
        elif all(abs(g-216)<=12 for g in gaps):result='LONG_SPAN'
        else:result='OTHER'
        baseline='LONG_LIKE' if key(r) in full else classify(r)[-1]
        data=stats[r['target']]
        data[result]+=1
        if baseline=='UNRESOLVED':data['other_'+result]+=1
        pair=sum(i in d and d[i][1] for i in (674,675))
        rows.append([*[r[k] for k in ('target','contig','tstart','tend','strand')],left,right,
                     *['.' if g is None else g for g in gaps],pair,baseline,result])
    for t,c in sorted(stats.items()):
        summary.append([t,*(c[k] for k in ('SHORT_SPAN','LONG_SPAN','OTHER','NO_TIPS',
                                            'other_SHORT_SPAN','other_LONG_SPAN'))])
    write(out/'spacing.tsv',('target contig start end strand left400 right400 span0 span24 span48 '
         'target_matches original diagnostic').split(),rows)
    write(out/'sensitivity.tsv',('target short_span long_span other no_tips '
         'unresolved_short_span unresolved_long_span').split(),summary)
    print((out/'sensitivity.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

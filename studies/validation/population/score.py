"""Re-score preselected raw PacBio reads and run threshold sensitivity checks."""
from pathlib import Path
import sys
from links import mx,tr


def study(src,dest):
    sites=mx.intervals(src/'targets.tsv')
    idx=mx.anchors(sites,src/'anchors.tsv')
    identities={}
    for r in tr.table(src/'samples.tsv',mx.META):
        q=r['query']
        if q in identities or r['molecule']!='SRR12277927.'+q.split('_')[1]:
            raise ValueError('invalid molecule key')
        identities[q]=r['sample'],r['molecule']
    samples={v[0] for v in identities.values()}
    if samples!={'SAMN15573791'}:raise ValueError('sample does not match')
    rows=list(mx.measure(sites,idx,tr.table(src/'map.tsv.gz',tr.ALIGN),identities))
    main=dest/'main'
    main.mkdir(exist_ok=True,parents=True)
    print(mx.score(sites,samples,rows,main))
    counts=[]
    for n in [2,3,4,5]:
        for k in sorted(sites):
            group=[r.copy() for r in rows if r['id']==k]
            counts.append([n,*mx.summarize((k,'SAMN15573791'),group,n)])
    tr.write(dest/'sensitivity.tsv',['min_words']+mx.PER,counts)


if __name__=='__main__':study(*map(Path,sys.argv[1:]))

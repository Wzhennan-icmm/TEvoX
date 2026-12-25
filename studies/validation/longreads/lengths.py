"""Describe the strongest deletions without converting any disagreement to an empty allele."""
from pathlib import Path
import csv
import sys
import re
from read_live import read,write
import tevox_reads as tr


def audit(root,out):
    bounds={r['id']:(int(r['start']),int(r['end'])) for r in read(root/'targets.tsv')}
    alt={(r['query'],r['id'],r['start'],r['end'])
         for r in read(out/'alignments.tsv') if r['result']=='OPPOSING_LENGTH'}
    calls=[]
    for r in read(root/'map.tsv.gz'):
        for q,k,u,v in sorted(alt):
            if (r['query'],r['tstart'],r['tend'])!=(q,u,v):continue
            a,b=bounds[k]
            if tr.score(r,a,b)[-1]!='OPPOSING_LENGTH':continue
            matches=[]
            x=int(u)
            for n,op in re.findall(r'(\d+)([=XID])',r['cigar']):
                n=int(n)
                if op in 'ID' and a-25<=x<=b+25:
                    matches.append((n,x,op))
                if op!='I':x+=n
            n,x,op=max(matches,default=(0,a,'.'))
            calls.append([k,q,r['strand'],r['mapq'],a,b,op,x,n,x-a,n-(b-a)])
            alt.remove((q,k,u,v))
    if alt:raise ValueError('unmatched length event')
    write(out/'disagreements.tsv','id query strand mapq first second gap position size offset size_error'.split(),calls)


if __name__=='__main__':
    csv.field_size_limit(8*1024*1024)
    for run in sys.argv[3:]:audit(Path(sys.argv[1])/run,Path(sys.argv[2])/run)

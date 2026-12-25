"""Sensitivity to unknown Sequel molecule IDs. Not an estimate of ZMW counts.

At each locus link accepted alignments if the SRA rows differ by at most
row_gap OR either reference endpoint differs by at most end_gap. Collapse
transitively, irrespective of direction. Pick highest MAPQ, then earliest
numeric row, then leftmost alignment. Also report only singleton groups.
The minimum three, both directions and no contrary lengths test uses every
original opposing alignment as a veto, including those not retained.
"""
from collections import Counter,defaultdict
from pathlib import Path
import sys

from orth_map import read,write

RUN='SRR10523781'
FIELDS=('run id selected name_is_row spans row_gap end_gap clusters plus minus '
        'singleton_plus singleton_minus opposed passes singleton_passes representative').split()


def spot(r):
    return int(r['query'].split('_',1)[0])


def components(rows,row_gap,end_gap):
    roots=list(range(len(rows)))
    def find(i):
        while i!=roots[i]:
            roots[i]=roots[roots[i]]
            i=roots[i]
        return i
    for key,limit in ((spot,row_gap),(lambda r:int(r['start']),end_gap),
                      (lambda r:int(r['end']),end_gap)):
        order=sorted(range(len(rows)),key=lambda i:key(rows[i]))
        for a,b in zip(order,order[1:]):
            if key(rows[b])-key(rows[a])<=limit:
                roots[find(b)]=find(a)
    result=defaultdict(list)
    for i,r in enumerate(rows):
        result[find(i)].append(r)
    return list(result.values())


def priority(r):
    return (-int(r['mapq']),spot(r),int(r['start']),int(r['end']),r['strand'])


def passed(counts,opposed):
    return int(not opposed and counts['+'] and counts['-'] and sum(counts.values())>=3)


def run(src,out):
    folder=src/RUN
    spots={r['id'] for r in read(folder/'spots.tsv.gz')}
    same=sum(k.split('_')[0]==k.split('_')[1] for k in spots)
    if not spots or same!=len(spots):
        raise ValueError('unexpected Sequel spot naming, review grouping')
    sites={r['id']:r for r in read(folder/'summary.tsv')}
    by_id=defaultdict(list)
    for r in read(folder/'alignments.tsv'):
        if r['query'] not in spots:raise ValueError('unknown spot')
        if r['result']==sites[r['id']]['allele']:
            by_id[r['id']].append(r)
    data=[]
    for k,s in sorted(sites.items()):
        rows=by_id[k]
        if len(rows)!=int(s['spans']):raise ValueError('inconsistent spans')
        opposed=int(s['opposed'])
        for row_gap,end_gap in ((1,20),(4,20),(4,100),(4,200)):
            groups=components(rows,row_gap,end_gap)
            strands=Counter(min(g,key=priority)['strand'] for g in groups)
            single=Counter(g[0]['strand'] for g in groups if len(g)==1)
            data.append([RUN,k,len(spots),same,len(rows),row_gap,end_gap,len(groups),
                         strands['+'],strands['-'],single['+'],single['-'],opposed,
                         passed(strands,opposed),passed(single,opposed),'MAPQ_then_row_then_start'])
    out.mkdir(parents=True,exist_ok=True)
    write(out/'zmw.tsv',FIELDS,data)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

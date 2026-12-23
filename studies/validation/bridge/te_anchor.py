"""Count exact base pairs that land in homologous host-flank intervals."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
from pathlib import Path
import re

from te_map import records, write


def flanks(a,b):
    return [(a-1200,a-500),(a-100,a),(b,b+100),(b+500,b+1200)]


def counts(row,query,target):
    n, q0, q1, t0, t1 = map(int,[row[1],row[2],row[3],row[7],row[8]])
    if row[4]=='-':
        q0,q1 = n-q1,n-q0
        query = n-query[1], n-query[0]
    if (query[0]-q0<1200 or q1-query[1]<1200 or target[0]-t0<1200 or t1-target[1]<1200):
        return None
    ranges = list(zip(flanks(*query),flanks(*target)))
    exact = [0]*4
    q,t = q0,t0
    cigar, = [tag[5:] for tag in row[12:] if tag.startswith('cg:Z:')]
    stop = 0
    for op in re.finditer(r'([1-9]\d*)([=XID])',cigar):
        if op.start()!=stop:
            raise ValueError('EQX CIGAR required')
        stop = op.end()
        length,code = int(op[1]),op[2]
        if code=='=' and q+length>query[0]-1200 and q<query[1]+1200:
            for i,((a,b),(c,d)) in enumerate(ranges):
                exact[i] += max(0,min(length,b-q,d-t)-max(0,a-q,c-t))
        if code!='D':
            q += length
        if code!='I':
            t += length
    if stop!=len(cigar) or q!=q1 or t!=t1:
        raise ValueError('CIGAR disagrees with coordinates')
    return exact


def run(loci, paf, output):
    pairs = records(loci)
    by_chrom = defaultdict(list)
    for r in pairs:
        by_chrom[r['droYak2_contig'],r['droEre1_contig']].append(r)
    hits = defaultdict(list)
    with paf.open() as f:
        for p in csv.reader(f,delimiter='\t'):
            if not 30<=int(p[11])<255 or 'tp:A:P' not in p:
                continue
            for r in by_chrom.get((p[0],p[5]),()):
                coords = [tuple(int(r[g+'_'+k]) for k in ('start','end')) for g in ('droYak2','droEre1')]
                vals = counts(p,*coords)
                if vals is not None:
                    hits[r['locus_id']].append((vals,p[4]))
    rows = []
    tally = defaultdict(Counter)
    for r in pairs:
        k = r['locus_id']
        evidence = hits[k]
        status = 'NO_SPAN' if not evidence else 'MULTIPLE'
        values, sign = ['.']*4,'.'
        if len(evidence)==1:
            values, sign = evidence[0]
            status = ('NEAR_FAIL' if min(values[1:3])<70 else
                      'FAR_FAIL' if min(values[0],values[3])<280 else 'BOTH_SIDES')
        rows.append(dict(locus_id=k,family=r['family'],screen=r['status'],spans=len(evidence),
                         strand=sign,distal_left=values[0],adjacent_left=values[1],
                         adjacent_right=values[2],distal_right=values[3],status=status))
        tally[r['status']][status]+=1
    write(output,list(rows[0]),rows)
    print(dict(tally))


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    for k in ['loci','paf','output']:
        p.add_argument('--'+k,type=Path,required=True)
    run(**vars(p.parse_args()))

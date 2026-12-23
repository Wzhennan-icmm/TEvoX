"""Test overlap with projected transcripts and predicted genes."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path

from polarity import SOURCE, records

TRACKS = [('yak','xeno'),('ere','xeno'),('yak','augustus')]


def score(loci,source,path):
    spans = defaultdict(list)
    for lid,r in loci:
        c,a,b = [r[source+'_'+k] for k in ('contig','start','end')]
        spans[c].append((lid,int(a),int(b)))
    with gzip.open(path,'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            if row[2] not in spans:
                continue
            start,end,cs,ce = map(int,row[4:8])
            for lid,x,y in spans[row[2]]:
                if x >= end or y <= start:
                    continue
                n = int(row[8])
                a = list(map(int,row[9].strip(',').split(',')))
                b = list(map(int,row[10].strip(',').split(',')))
                if len(a)!=n or len(b)!=n:
                    raise ValueError('unequal exon columns')
                exons = sum(max(0,min(y,h)-max(x,l)) for l,h in zip(a,b))
                cds = sum(max(0,min(y,h,ce)-max(x,l,cs)) for l,h in zip(a,b))
                yield lid,source,row[1],row[12],y-x,exons,cds


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('priority','candidates','data','output'):
        p.add_argument('--'+name, required=True, type=Path)
    args = p.parse_args()
    loci = records(args.priority)+records(args.candidates,True)
    with args.output.open('x') as out:
        write = csv.writer(out,delimiter='\t',lineterminator='\n').writerow
        write(['track','id','source','transcript','gene','length','exon_overlap','cds_overlap'])
        for source,track in TRACKS:
            filename = SOURCE[source]+'.'+track+'.txt.gz'
            for line in score(loci,source,args.data/filename):
                write([track,*line])

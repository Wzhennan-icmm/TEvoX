"""Keep every alignment covering a nominated interval, including secondary paths."""
from collections import defaultdict
from pathlib import Path
import csv
import hashlib
import os
import sys
from orth_map import read,write


def compact(folder,fields):
    csv.field_size_limit(8*1024*1024)
    spans=defaultdict(list)
    for r in read(folder/'targets.tsv'):
        spans[r['contig']].append((int(r['start']),int(r['end'])))
    source=folder/'map.tsv.gz'
    tmp=folder/'in_panel.tsv.gz'
    if (folder/'selection.tsv').exists():raise ValueError('already processed')
    h=hashlib.sha256()
    stats=[0,0]
    def take():
        for r in read(source):
            if list(r)!=fields:raise ValueError('wrong map schema')
            cells=[r[k] for k in fields]
            h.update(('\t'.join(cells)+'\n').encode())
            stats[0]+=1
            if any(int(r['tstart'])<=a and int(r['tend'])>=b for a,b in spans.get(r['contig'],())):
                stats[1]+=1
                yield cells
    write(tmp,fields,take())
    if sum(1 for r in read(tmp))!=stats[1]:raise ValueError('compression mismatch')
    write(folder/'selection.tsv',['total','overlapping','all_rows_sha256'],[[*stats,h.hexdigest()]])
    os.replace(tmp,source)


if __name__=='__main__':
    from read_live import FIELDS
    compact(Path(sys.argv[1]),FIELDS)

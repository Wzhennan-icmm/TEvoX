"""Sensitivity check requiring two independent matching-length templates."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median_low
import sys
from crossings import OUT
from indels import masks


def matching(hits):
    if len({r['state'] for r in hits}) != 1 or hits[0]['state'] == '?':
        return False
    target = '1' if hits[0]['state'] == 'F' else '0'
    if sum(h['long'] == target for h in hits) < 2:
        return False
    if len({(h['contig'], h['strand']) for h in hits}) != 1:
        return False
    return all(max(int(h[k]) for h in hits)-min(int(h[k]) for h in hits) <= 8 for k in ['start','end'])


def run(merged, audit, output):
    known = masks(merged)
    sources = defaultdict(dict)
    with audit.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            sources[r['locus_id'],r['genome_id']][r['source']] = r
    with output.open('x') as f:
        print('locus_id','genome_id','contig','start','end','strand','state','sources','mask',sep='\t',file=f)
        for (key, g), calls in sorted(sources.items()):
            hits = list(calls.values())
            if not matching(hits):
                continue
            h = hits[0]
            if g == OUT and any(known(OUT,r['contig'],int(r['start'])-20,int(r['end'])+20) for r in hits):
                continue
            a,b = (median_low(int(r[k]) for r in hits) for k in ['start','end'])
            print(key,g,h['contig'],a,b,h['strand'],h['state'],','.join(sorted(calls)),'.',sep='\t',file=f)


if __name__ == '__main__':
    run(*map(Path,sys.argv[1:]))

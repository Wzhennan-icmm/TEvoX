"""Recheck exact matches after excluding all clustered Sequel records."""
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zmw import components, RUN
from read_live import read
import tips
import tevox_reads as tr


def run(src,out):
    def write(tmp,name,fields,rows):
        tr.write(tmp/(name+'.tsv'),fields,([r[k] for k in fields] for r in rows))
    s=out/RUN
    counts={r['id']:int(r['singleton_plus'])+int(r['singleton_minus'])
            for r in read(out/'zmw.tsv') if r['end_gap']=='200' and r['row_gap']=='4'}
    by=defaultdict(list)
    for r in read(s/'alignments.tsv'):
        if r['result']=='SHORT':
            by[r['id']].append(r)
    kept=[]
    for key,n in sorted(counts.items()):
        rows=[c[0] for c in components(by[key],4,200) if len(c)==1]
        if len(rows)!=n:
            raise ValueError('inconsistent singleton set')
        kept+=rows
    with TemporaryDirectory(dir=out) as tmp:
        p=Path(tmp)/RUN
        p.mkdir()
        write(p,'summary',tr.SUMMARY,read(s/'summary.tsv'))
        write(p,'representatives',tr.AUDIT,kept)
        tips.run(src,Path(tmp),RUN)
        for file in ('tips','positions','representatives'):
            (p/(file+'.tsv')).replace(s/('isolated_'+file+'.tsv'))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

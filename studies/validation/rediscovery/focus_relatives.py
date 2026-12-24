"""Single-query calls in relatives. These species do not count as independent outgroups."""
from pathlib import Path
import csv
import gzip
import subprocess
import sys
from focus import FLANK, loc, read, write

RELATIVES = ('orena','santomea','teissieri')


def align(refs, data):
    for g in RELATIVES:
        cmd = ['minimap2','-cx','asm20','-k12','-w6','-t1','-p0.4','-N20','--eqx',
               str(refs/(g+'.fa.gz')),str(data/'long.fa')]
        with gzip.open(data/(g+'.paf.gz'),'wb') as out, subprocess.Popen(cmd,stdout=subprocess.PIPE) as p:
            for line in p.stdout:
                out.write(line)
            if p.wait():
                raise RuntimeError(g)


def score(data, out):
    table = []
    sizes = {r['locus_id']+'.'+r['sample']:int(r['end'])-int(r['start'])
             for r in read(Path(__file__).with_name('focus.tsv'))}
    for g in RELATIVES:
        with gzip.open(data/(g+'.paf.gz'),'rt') as f:
            hits = list(csv.reader(f,delimiter='\t'))
        for q, n in sorted(sizes.items()):
            calls = [loc.trace(r,n,n,FLANK) for r in hits if r[0]==q]
            spanning = [h for h in calls if h is not None]
            if len(spanning)==1 and spanning[0]['primary'] and 40<=spanning[0]['mapq']<255:
                h = spanning[0]
                table.append((g,q,len(calls),h['state'],h['contig'],h['start'],h['end'],
                              h['body_matches'],h['body_paired']))
            else:
                table.append((g,q,len(calls),'?',*(['.']*5)))
    write(out/'relatives.tsv','genome query alignments state contig start end matches paired'.split(),table)


if __name__ == '__main__':
    {'align':align, 'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

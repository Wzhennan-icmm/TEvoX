"""Apply the four-window and multi-source sensitivity rule to the alternate assembly."""
from pathlib import Path
from fit import read, key, fit
import sys


def compare(base,out):
    records=[]
    for k,name in [(1,'middle'),(2,'real'),(2,'alternate')]:
        target = {'middle':{'takahashii','ficusphila'},'real':{'droAna2'},'alternate':{'elegans'}}[name]
        records.extend(r for r in read(base/f'chain/stage{k}/calls.tsv') if r['genome_id'] in target)
        four={key(r) for r in read(base/name/'return/audit.tsv') if r['four']=='SUPPORTED'}
        records.extend(r for r in read(base/name/'calls.tsv')
                       if r['genome_id'] in target and r['locus_id'].startswith('S')
                       and len(r['observed'].split(','))>=2 and key(r) in four)
    fit(base,out,[('tight',read(base/'inputs/seed.tsv'),records)],('strict','far_strict'))


if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))

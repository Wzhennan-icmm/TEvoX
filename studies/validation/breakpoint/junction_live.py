"""Produce five verified, pre-oriented windows using the alpha.17 study intermediates."""
from pathlib import Path
import csv
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records
from tevox_breakpoint import INPUT, write


def run(source,out):
    target = {'droYak2':(484,'yakuba'),'droEre1':(478,'erecta'),
              'dm6':(0,'melanogaster'),'droSim1':(0,'simulans'),'droSec1':(0,'simulans')}
    with (source/'outer.tsv').open() as f:
        coords = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
    rows = []
    for k,seq in fasta_records(source/'outer.fa'):
        if k not in target:
            continue
        r = coords[k]
        n,g = target[k]
        a = int(r['expected_left'])
        if r['strand']!='+' or a-int(r['a'])!=3000 or len(seq)!=6000:
            raise ValueError('invalid alpha.17 window')
        rows.append((k,'long' if n else 'short',g,r['contig'],a-500,'+',a,a+n,
                     seq[2500:3500+n].decode()))
    if {r[0] for r in rows}!=target.keys():
        raise ValueError('missing window')
    write(out,INPUT,rows)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

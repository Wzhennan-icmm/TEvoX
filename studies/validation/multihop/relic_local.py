"""Supplementary local GCA comparison for all four-way copy passes."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
from copy_summary import SAMPLES, keyed, table
from tevox_orthology import sequences


WING = 5400
HEADER = 'qstart qend sstart send bitscore evalue pident length qseq sseq'


def interval(x, n):
    if x<WING-500:
        return 0
    if x<WING:
        return 1
    if x<WING+n:
        return 2
    if x<WING+n+500:
        return 3
    return 4


def assess(q, s, folder):
    for name, seq in [('q',q),('s',s)]:
        (folder/name).write_bytes(b'>region\n'+seq+b'\n')
    cmd = ['blastn','-task','blastn','-query',str(folder/'q'),'-subject',str(folder/'s'),
           '-word_size','7','-dust','yes','-reward','1','-penalty','-1','-gapopen','3',
           '-gapextend','2','-evalue','.01','-outfmt','6 '+HEADER]
    raw = subprocess.run(cmd,check=True,text=True,capture_output=True).stdout
    for line in raw.splitlines():
        row = dict(zip(HEADER.split(),line.split()))
        x,y = int(row['qstart'])-1,int(row['sstart'])-1
        step = 1 if int(row['send'])>y else -1
        counts = [0]*5
        for a,b in zip(row.pop('qseq'),row.pop('sseq')):
            i,j = interval(x,len(q)-2*WING),interval(y,len(s)-2*WING)
            if a==b and a.upper() in 'ACGT' and i==(j if step>0 else 4-j):
                counts[i]+=1
            x += a!='-'
            y += step*(b!='-')
        yield dict(**row,strand='+' if step==1 else '-',left_far=counts[0],left_near=counts[1],
                   body=counts[2],right_near=counts[3],right_far=counts[4])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ['results','genomes','output']:
        p.add_argument(key,type=Path)
    args = p.parse_args()
    targets = [k for k,r in keyed(args.results/'copy-leads.tsv').items() if r['n_pass']=='4']
    windows = {}
    for sample in SAMPLES:
        if not sample.startswith('GCA'):
            continue
        calls = keyed(args.results/'copy'/sample/'audit.tsv')
        fa, = args.genomes.glob(sample+'.*.fa')
        assembly = sequences(fa)
        for k in targets:
            r = calls[k]
            a,b = int(r['start']),int(r['end'])
            seq = assembly[r['contig']][a-WING:b+WING]
            if len(seq)!=b-a+2*WING:
                raise ValueError('insufficient flanks')
            windows[k,sample]=seq
        del assembly
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for k in targets:
            q,s = (windows[k,g] for g in ['GCA_047112585','GCA_047116545'])
            for hit in assess(q,s,Path(tmp)):
                rows.append(dict(locus_id=k,**hit))
    table(args.output,rows)


if __name__=='__main__':
    main()

"""Reciprocal, disjoint distal flank checks for two distant fly outgroups."""
import argparse
import csv
from collections import Counter, defaultdict
import gzip
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'ancient'))
from crossings import read, OUT
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"scripts"))
from tevox_reciprocal import anchor, INSET, SIZE

PANEL = [OUT, 'elegans']
INNER = ['dm6','droEre1','droSec1','droSim1','droYak2']


def fetch(paths, calls, directory):
    query = directory/'distal.fa'
    with query.open('wb') as target:
        for g, path in zip(PANEL,paths):
            seqs = {}
            with (gzip.open(path,'rb') if path.suffix == '.gz' else path.open('rb')) as f:
                for line in f:
                    if line.startswith(b'>'):
                        dna = seqs[line.split()[0][1:].decode()] = bytearray()
                    else:
                        dna.extend(line.strip().upper())
            for name, row in sorted(calls.items()):
                if row['genome_id'] != g:
                    continue
                seq = seqs[row['contig']]
                x,y = int(row['start'])-INSET,int(row['end'])+INSET
                for side, a, b in [('L',x-SIZE,x),('R',y,y+SIZE)]:
                    if a >= 0 and b <= len(seq) and seq[a:b].count(b'N') < .1*SIZE:
                        target.write(('>'+name+'.'+side+'\n').encode()+seq[a:b]+b'\n')
    for t in INNER:
        with (directory/(t+'.paf')).open('w') as f, (directory/(t+'.log')).open('w') as log:
            subprocess.run(['minimap2','-x','asm20','-k13','-w7','-m35','-n3','-s40','-p0.4',
                            '-N10','-t1','-c','--eqx',paths[0].parent/(t+'.fa'),query],
                            stdout=f,stderr=log,check=True)


def run(args):
    root, output = args.baseline, args.output
    sources = read([root/'short/calls.tsv',root/'indels/calls.tsv'])
    calls = {}
    for tag,path in [('both',root/'project-final/calls.tsv'),('native',root/'project-final/matching.tsv'),
                     ('k11',root/'outer-calls/matching.tsv'),
                     ('fixed',args.data/'locate-fixed/calls.tsv'),
                     ('fixed_native',args.data/'locate-fixed/matching.tsv'),
                     ('fixed11',args.data/'locate-fixed-k11/calls.tsv'),
                     ('fixed11_native',args.data/'locate-fixed-k11/matching.tsv'),
                     ('new',args.data/'locate/calls.tsv'),
                     ('distal',args.data/'locate-distal/calls.tsv')]:
        for lid, group in read([path]).items():
            for g,r in group.items():
                if g in PANEL:
                    calls['.'.join((tag,g,lid))] = r
    output.mkdir(parents=True)
    if not args.replay:
        fetch([args.fly/'droAna2.fa',args.refs/'elegans.fa.gz'],calls,output)
    paf = defaultdict(list)
    for t in INNER:
        with ((args.replay or output)/(t+'.paf')).open() as f:
            for row in csv.reader(f,delimiter='\t'):
                paf[t,row[0]].append(row)
    totals = defaultdict(Counter)
    with (output/'anchors.tsv').open('w') as f, (output/'loci.tsv').open('w') as fo:
        print('method','outgroup','locus_id','source','side','result','hit','offset',sep='\t',file=f)
        print('method','outgroup','locus_id','state','consistent_pairs','conflicts','result',sep='\t',file=fo)
        for name, row in sorted(calls.items()):
            method,g,lid = name.split('.')
            pairs, conflicts = 0,0
            for t in row['sources'].split(','):
                results = []
                for side in 'LR':
                    status, location, offset = anchor(paf[t,name+'.'+side],side,row,sources[lid][t])
                    print(method,g,lid,t,side,status,location,offset,sep='\t',file=f)
                    results.append(status)
                pairs += results == ['MATCH','MATCH']
                conflicts += 'CONFLICT' in results
            status = 'CONFLICT' if conflicts else 'SUPPORTED' if pairs >= 2 else 'UNRESOLVED'
            print(method,g,lid,row['state'],pairs,conflicts,status,sep='\t',file=fo)
            totals[method,g,lid[0]][status] += 1
    with (output/'summary.tsv').open('w') as f:
        print('method','outgroup','panel','calls','supported','unresolved','conflict',sep='\t',file=f)
        for keys, counts in sorted(totals.items()):
            print(*keys,sum(counts.values()),counts['SUPPORTED'],counts['UNRESOLVED'],counts['CONFLICT'],
                  sep='\t',file=f)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ['baseline','data','output','fly','refs','replay']:
        ap.add_argument('--'+key,type=Path,required=key in ('baseline','data','output'))
    args = ap.parse_args()
    if not args.replay and not (args.fly and args.refs):
        ap.error('provide --replay or both --fly and --refs')
    run(args)

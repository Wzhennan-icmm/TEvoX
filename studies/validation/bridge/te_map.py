"""Map empirical empty alleles and full-length relative intermediates."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'outgroups'))
from te_panel import INGROUP, TARGETS, OPTIONS, coordinates, retained, records, digest
from tevox_direct import INSET, SPAN, WINDOW
from te_score import write

RELATIVES = ('santomea','teissieri','orena')
CARRIERS = ('droYak2','droEre1')
NEAR = ('dm6','droSec1','droSim1')


def ref(fly, outer, g):
    if g in INGROUP or g=='droAna2':
        return fly/(g+'.fa')
    return outer/(g+'.fa.gz')


def seqs(path):
    data = {}
    with (gzip.open(path,'rb') if path.suffix=='.gz' else path.open('rb')) as f:
        for line in f:
            if line.startswith(b'>'):
                name = line.split()[0][1:].decode()
                if name in data:
                    raise ValueError('duplicate FASTA contig')
                seq = data[name] = bytearray()
            else:
                seq.extend(line.strip().upper())
    return data


def make_queries(args, sites, mode):
    folder = args.output
    rows = []
    with (folder/'templates.fa').open('xb') as f:
        for g, members in sorted(sites.items()):
            genome = seqs(ref(args.fly,args.outer,g))
            for lid, c, a, b in members:
                dna = genome[c]
                if not 0<=a<=b<=len(dna):
                    raise ValueError('incorrect coordinates')
                x,y = ((a+b)//2,)*2 if mode=='empty' else (a,b)
                ok = int(x>=SPAN+INSET and y+SPAN+INSET<=len(dna))
                rows.append(dict(locus_id=lid,source=g,contig=c,start=x,end=y,
                                 old_start=a,old_end=b,complete=ok))
                if not ok:
                    continue
                entries = {'join':dna[x-WINDOW:x]+dna[y:y+WINDOW],
                           'L':dna[x-INSET-SPAN:x-INSET],'R':dna[y+INSET:y+INSET+SPAN]}
                if mode!='empty':
                    entries['full'] = dna[x-WINDOW:y+WINDOW]
                for name, seq in entries.items():
                    f.write(f'>{lid}.{g}.{name}\n'.encode()+seq+b'\n')
            del genome
    write(folder/'templates.tsv','locus_id source contig start end old_start old_end complete'.split(),rows)


def run(args):
    folder = args.output
    sites = defaultdict(list)
    if args.mode=='empty':
        for row in retained(args.dual):
            for g,(c,a,b) in coordinates(row).items():
                if g in INGROUP and row[g]=='0':
                    sites[g].append((row['locus_id'],c,a,b))
        targets = TARGETS
    elif args.mode=='carriers':
        for row in records(args.sites):
            if row['status'] not in ('ONE_LABEL','TWO_LABELS'):
                continue
            for g in CARRIERS:
                sites[g].append((row['locus_id'],row[g+'_contig'],int(row[g+'_start']),int(row[g+'_end'])))
        targets = RELATIVES
    else:
        for row in records(args.sites):
            sites[row['source']].append((row['locus_id'],row['contig'],int(row['start']),int(row['end'])))
        targets = NEAR+TARGETS
    folder.mkdir(parents=True)
    make_queries(args,sites,args.mode)
    query = folder/'templates.fa'
    with (folder/'inputs.tsv').open('x') as f:
        print('file','sha256',sep='\t',file=f)
        print(query.name,digest(query),sep='\t',file=f)
        for g in sorted(set(sites)|set(targets)):
            path = ref(args.fly,args.outer,g)
            print(path.name,digest(path),sep='\t',file=f)
        if query.stat().st_size==0:
            return
        for target in targets:
            print(args.mode,target,flush=True)
            path = ref(args.fly,args.outer,target)
            cmd = ['minimap2',*OPTIONS,'-t1',path,query]
            with (folder/(target+'.log')).open('x') as log:
                raw = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=log,check=True).stdout
            (folder/(target+'.paf.gz')).write_bytes(gzip.compress(raw,mtime=0))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['empty','carriers','project'])
    for a in ['fly','outer','output','dual','sites']:
        p.add_argument('--'+a,type=Path,required=a not in ('dual','sites'))
    args = p.parse_args()
    if not (args.dual if args.mode=='empty' else args.sites):
        p.error('need --dual for empty or --sites for carriers/project')
    run(args)

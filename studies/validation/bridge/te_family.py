"""Screen the original unresolved two-carrier panel and retain every rejection."""
import argparse
import csv
from collections import Counter,defaultdict
import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from te_map import CARRIERS, HERE, seqs, write, digest, records
sys.path.insert(0,str(HERE.parent/'independent'))
from families import exclusion_key
from library import EXCLUDED, HEADER, checked, library
from tevox_junctions import diverse


def select(screens, states):
    chosen = {}
    for row in records(screens):
        if row['pattern'] in ('??+??+','??+??1','??1??+'):
            chosen[row['locus_id']] = {k:row[k] for k in ['locus_id','family','pattern']}
    if len(chosen)!=597:
        raise ValueError('expected historical alpha.8 two-carrier set')
    with gzip.open(states,'rt') as f:
        header = f.readline().rstrip().split('\t')
        for line in f:
            lid = line.split('\t',1)[0]
            if lid not in chosen:
                continue
            row = dict(zip(header,line.strip().split('\t')))
            g = row['genome_id']
            if g in CARRIERS:
                if not row['state'].startswith('PRESENT_') or row['claimable']!='true':
                    raise ValueError('missing original occupied allele')
                for k in ['contig','start','end','state']:
                    chosen[lid][g+'_'+k] = row[k]
    return chosen


def enough(row,coverage,identity):
    return (float(row['evalue']) <= 1e-8 and float(row['pident'])>=identity and
            int(row['qend'])-int(row['qstart'])+1>=coverage*int(row['qlen']))


def blast(folder,name,word,dust,limit):
    subprocess.run(['blastn','-task','blastn','-word_size',str(word),'-dust',dust,
                    '-db',name,'-query','bodies.fa','-max_target_seqs',str(limit),
                    '-evalue','1e-8','-outfmt','6 '+' '.join(HEADER),
                    '-num_threads','1','-out','out.tsv'],cwd=folder,check=True)
    with (folder/'out.tsv').open() as f:
        yield from csv.DictReader(f,fieldnames=HEADER,delimiter='\t')


def database(folder,name):
    subprocess.run(['makeblastdb','-in',name+'.fa','-dbtype','nucl','-out',name],
                   stdout=subprocess.DEVNULL,cwd=folder,check=True)


def verdict(r):
    if EXCLUDED.search(r['family']):
        return 'EXCLUDED_NAME'
    if any(not r[g+'_diverse'] for g in CARRIERS):
        return 'LOW_QUALITY'
    if r['excluded_match']:
        return 'EXCLUDED_SEQUENCE'
    if not r['shared_refs']:
        return 'NO_SHARED_REFERENCE'
    return 'TWO_LABELS' if r['pattern']=='??+??+' else 'ONE_LABEL'


def run(args,folder):
    out = args.output
    chosen = select(args.screens,args.states)
    print('initial',len(chosen),flush=True)
    with (folder/'bodies.fa').open('wb') as q, (folder/'excluded.fa').open('wb') as ref:
        for g in ('dm6','droAna2','droEre1','droSec1','droSim1','droYak2'):
            genome = seqs(args.fly/(g+'.fa'))
            with (args.merged/(g+'.bed')).open() as bed:
                for c,a,b,mid,_,_,fam,_ in csv.reader(bed,delimiter='\t'):
                    if exclusion_key(fam) in ('DNAREP1_DM','TART_DV'):
                        ref.write(f'>{mid}\n'.encode()+genome[c][int(a):int(b)]+b'\n')
            if g in CARRIERS:
                for lid,r in sorted(chosen.items()):
                    c,a,b = (r[g+'_'+k] for k in ('contig','start','end'))
                    seq = bytes(genome[c][int(a):int(b)])
                    valid = len(seq)>=60 and diverse(seq)
                    r[g+'_diverse'] = int(valid)
                    if valid and not EXCLUDED.search(r['family']):
                        q.write(f'>{lid}.{g}\n'.encode()+seq+b'\n')
            del genome
    meta = library(list(checked(args.library,False)),folder,{})
    if not isinstance(meta,dict) or len(meta)!=5126:
        raise ValueError('library mismatch')
    paths = [folder/'bodies.fa',folder/'library.fa',folder/'excluded.fa',args.screens,args.states,args.controls]
    write(out/'inputs.tsv',['file','sha256'],[dict(file=p.name,sha256=digest(p)) for p in paths])
    flagged = {r['sseqid'] for r in records(args.controls) if r['qseqid'].startswith(
                ('DNAREP1_DM.','TART_DV.')) and r['strong']=='1'}
    print('reference data and templates ready',flush=True)
    hits,excluded = defaultdict(set),set()
    for name in ('excluded','library'):
        database(folder,name)
    with (out/'hits.tsv').open('w') as log:
        w = csv.writer(log,delimiter='\t',lineterminator='\n')
        w.writerow(['panel','dust',*HEADER,'action'])
        for dust in ['yes','no']:
            for r in blast(folder,'excluded',11,dust,20):
                if enough(r,.70,85):
                    excluded.add(r['qseqid'].split('.')[0])
                    w.writerow(['excluded',dust,*r.values(),'veto'])
        for r in blast(folder,'library',7,'yes',len(meta)):
            if not enough(r,.60,70):
                continue
            name = r['sseqid']
            blocked = any(EXCLUDED.search(x) for x in [name,*(meta[name][k] for k in ('Sub-95','Sub-90','Sub-80'))])
            action = 'excluded_alias' if blocked else 'control' if name in flagged else 'allowed'
            w.writerow(['library','yes',*r.values(),action])
            if action=='allowed':
                hits[r['qseqid']].add(name)
    for lid,r in chosen.items():
        shared = set.intersection(*(hits[lid+'.'+g] for g in CARRIERS))
        r.update(shared_refs=len(shared),references=','.join(sorted(shared)) or '.',
                 excluded_match=int(lid in excluded))
        r['status'] = verdict(r)
    write(out/'loci.tsv',list(next(iter(chosen.values()))),chosen.values())
    print(Counter(r['status'] for r in chosen.values()))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for key in ['screens','states','fly','merged','controls','library','output']:
        p.add_argument('--'+key,type=Path,required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True)
    with TemporaryDirectory(dir=args.output) as tmp:
        run(args, Path(tmp))

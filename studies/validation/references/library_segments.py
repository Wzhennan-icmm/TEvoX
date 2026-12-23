"""Check whether older annotated copies match the same part of each reference."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from library import HEADER, candidates, digest, emit, fasta, read

PANEL = '5537bc99a9552c225d59135faafce58e4ccd4e937a38352db7e3a3b66214b80b'


def build(fly, merged, path):
    labels = {}
    with path.open('xb') as f:
        for g in read(merged/'genomes.tsv'):
            seqs = fasta(fly/(g['genome_id']+'.fa'))
            with (merged/g['te_annotation']).open() as bed:
                for c,a,b,name,_,_,family,_ in csv.reader(bed,delimiter='\t'):
                    seq = seqs[c][int(a):int(b)]
                    if len(seq) < 60 or b'N' in seq:
                        continue
                    if name in labels:
                        raise ValueError('duplicate source member')
                    f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
                    labels[name] = family
            del seqs
    if len(labels) != 199433 or digest(path) != PANEL:
        raise ValueError('incorrect historical panel')
    return labels


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ('results','fly','merged','output'):
        p.add_argument('--'+k,required=True,type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True)
    wanted = defaultdict(set)
    refs = fasta(args.results/'library.fa')
    loci = candidates()
    for row in read(args.results/'hits.tsv'):
        if row['qseqid'].split('.')[0] in loci and row['strong']=='1':
            a, b = sorted(map(int,(row['sstart'],row['send'])))
            wanted[row['sseqid']].update(range(a,b+1))
    details, spans = [], defaultdict(set)
    with TemporaryDirectory(dir=args.output) as d:
        folder = Path(d)
        labels = build(args.fly,args.merged,folder/'bodies.fa')
        with (folder/'references.fa').open('xb') as f:
            for k in sorted(wanted):
                f.write(b'>'+k.encode()+b'\n'+refs[k]+b'\n')
        subprocess.run(['makeblastdb','-in','bodies.fa','-dbtype','nucl','-out','db'],
                       check=True,cwd=folder,stdout=subprocess.DEVNULL)
        if wanted:
            cmd = ['blastn','-task','blastn','-query','references.fa','-db','db',
                   '-word_size','9','-dust','yes','-evalue','1e-8','-max_target_seqs','5000',
                   '-outfmt','6 '+' '.join(HEADER)]
            proc = subprocess.run(cmd,check=True,cwd=folder,capture_output=True,text=True)
            for r in csv.DictReader(proc.stdout.splitlines(),delimiter='\t',fieldnames=HEADER):
                hit = r['qseqid']
                a,b = sorted(map(int,(r['qstart'],r['qend'])))
                spans[hit].update(range(a,b+1))
                details.append([*r.values(),labels[r['sseqid']],len(wanted[hit].intersection(range(a,b+1)))])
    emit(args.output/'hsps.tsv',[*HEADER,'old_label','overlap_bp'],details)
    summary = []
    for k in sorted(wanted):
        x, y = wanted[k], spans[k]
        summary.append([k,len(refs[k]),min(x),max(x),len(x),sum(h[0]==k for h in details),
                        min(y,default='.'),max(y,default='.'),len(y),len(x & y)])
    emit(args.output/'support.tsv', 'reference length body_min body_max body_bases hsps '
         'prior_min prior_max prior_bases common_bases'.split(),summary)


if __name__=='__main__':
    main()

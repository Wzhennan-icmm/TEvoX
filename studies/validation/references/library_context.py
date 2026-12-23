"""Test whether raw consensus matches extend outside candidate boundaries."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import subprocess
import tempfile

from library import HEADER, OLD, candidates, emit, fasta, read


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ('results','assemblies','fly','projections','output'):
        p.add_argument('--'+k, type=Path, required=True)
    args = p.parse_args()
    records = candidates()
    wanted = defaultdict(set)
    for row in read(args.results/'hits.tsv'):
        locus = row['qseqid'].split('.')[0]
        if locus in records and row['strong']=='1':
            wanted[row['qseqid']].add(row['sseqid'])
    targets = defaultdict(list)
    for g, old in OLD.items():
        for k,r in records.items():
            key = k+'.'+g+'.'+old
            if key in wanted:
                c, a, b = [r[g[1:]+'_'+column] for column in ('contig','start','end')]
                targets[args.fly/(old+'.fa')].append((key,c,int(a),int(b)))
    for r in read(args.projections):
        key = r['locus_id']+'.'+r['sample']
        if key in wanted and r['status']=='PASS':
            accession = r['sample'].split('.')[1]
            path, = args.assemblies.glob(accession+'.*.fa')
            targets[path].append((key,r['contig'],int(r['start']),int(r['end'])))
    subjects = fasta(args.results/'library.fa')
    offsets, output = {}, []
    with tempfile.TemporaryDirectory(dir=args.output.parent) as d:
        folder = Path(d)
        with (folder/'query.fa').open('xb') as f:
            for path, queries in targets.items():
                seqs = fasta(path)
                for k,c,a,b in queries:
                    start = max(0,a-5000)
                    offsets[k] = (a-start,b-start)
                    f.write(b'>'+k.encode()+b'\n'+seqs[c][start:b+5000]+b'\n')
                del seqs
        if set(offsets) != set(wanted):
            raise ValueError('missing matched query')
        with (folder/'refs.fa').open('xb') as f:
            for rid in sorted(set().union(*wanted.values())):
                f.write(b'>'+rid.encode()+b'\n'+subjects[rid]+b'\n')
        if wanted:
            cmd = ['blastn','-task','blastn','-query','query.fa','-subject','refs.fa',
                   '-word_size','7','-dust','yes','-evalue','1e-8','-outfmt','6 '+' '.join(HEADER)]
            proc = subprocess.run(cmd,cwd=folder,capture_output=True,text=True,check=True)
            for r in csv.DictReader(proc.stdout.splitlines(),delimiter='\t',fieldnames=HEADER):
                q, hit = r['qseqid'],r['sseqid']
                a,b = offsets[q]
                x,y = int(r['qstart'])-1, int(r['qend'])
                if hit in wanted[q] and min(y,b) > max(x,a):
                    output.append([*r.values(),b-a,min(y,b)-max(x,a),max(0,a-x),max(0,y-b)])
    emit(args.output, [*HEADER,'body_length','body_span','left_extension','right_extension'],output)


if __name__=='__main__':
    main()

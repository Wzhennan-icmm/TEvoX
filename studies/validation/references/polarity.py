"""Compare both sequence configurations at each prespecified candidate."""
import argparse
import csv
import gzip
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

WIDTH = 400
FIELDS = 'qseqid sseqid qlen qstart qend sstart send bitscore evalue qseq sseq'
OPTIONS = ('-task blastn -word_size 9 -dust yes -reward 2 -penalty -3 '
           '-gapopen 5 -gapextend 2 -evalue 1e-8 -max_target_seqs 100').split()
PANEL = ['dm6','droSim1','droSec1','droAna2']
SOURCE = {'yak': 'droYak2','ere': 'droEre1'}


def read_fasta(fasta):
    seqs = {}
    with fasta.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                current = seqs[line.split()[0][1:].decode()] = bytearray()
            else:
                current.extend(line.strip().upper())
    return seqs


def records(priority, supplement=False):
    with priority.open() as f:
        chosen = list(csv.DictReader(f, delimiter='\t'))
    if supplement:
        if len(chosen) != 134 or chosen[102]['pairs'] != '1059':
            raise ValueError('expected the original candidate panel including row 103')
        return [('C103',chosen[102])]
    if len(chosen) != 14:
        raise ValueError('expected the 14 preselected candidates')
    return [(f'P{i:02d}',r) for i,r in enumerate(chosen,1)]


def queries(fly, priority, output, supplement=False):
    chosen = records(priority, supplement)
    with output.open('wb') as out:
        for source, species in SOURCE.items():
            sequences = read_fasta(fly/(species+'.fa'))
            for lid, r in chosen:
                c, a, b = (r[source+'_'+s] for s in ('contig','start','end'))
                a, b = int(a), int(b)
                seq = sequences[c]
                if not WIDTH <= a < b <= len(seq)-WIDTH:
                    raise ValueError('invalid coordinates')
                for mode, segment in [('full',seq[a-WIDTH:b+WIDTH]),
                                      ('join',seq[a-WIDTH:a]+seq[b:b+WIDTH])]:
                    out.write(f'>{lid}.{source}.{mode}\n'.encode()+segment+b'\n')
            del sequences


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1<<20), b''):
            h.update(chunk)
    return h.hexdigest()


def search(args):
    out = args.output.resolve()
    with (out/(args.species+'.log')).open('w') as log, tempfile.TemporaryDirectory(dir=out) as tmp:
        if args.species in PANEL:
            path = (args.fly/(args.species+'.fa')).resolve()
            fasta = path
        else:
            path = args.genomes/(args.species+'.fa.gz')
            fasta = Path(tmp)/'genome.fa'
            with gzip.open(path, 'rb') as gz, fasta.open('wb') as f:
                shutil.copyfileobj(gz, f)
        print(args.species, digest(path), flush=True, file=log)
        subprocess.run(['makeblastdb','-dbtype','nucl','-in',str(fasta),'-out','genome'],
                       stdout=log, stderr=log, cwd=tmp, check=True)
        subprocess.run(['blastn',*OPTIONS,'-query',str(out/'panel.fa'),'-db','genome',
                        '-num_threads','1','-outfmt','6 '+FIELDS,'-out','hits.tsv'],
                       stdout=log, stderr=log, cwd=tmp, check=True)
        with (Path(tmp)/'hits.tsv').open('rb') as f, gzip.open(out/(args.species+'.tsv.gz'),'wb') as dst:
            shutil.copyfileobj(f,dst)


def prepare():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fly', type=Path, required=True)
    p.add_argument('--priority', type=Path, required=True)
    p.add_argument('--genomes', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--species')
    p.add_argument('--supplement', action='store_true')
    args = p.parse_args()
    if args.species:
        if not args.species.isascii() or not args.species.isalnum():
            p.error('invalid species ID')
        search(args)
    else:
        args.output.mkdir(parents=True)
        queries(args.fly, args.priority, args.output/'panel.fa',args.supplement)


if __name__ == '__main__':
    prepare()

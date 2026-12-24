"""Additional annotation library. Search the six complete UCSC tracks one at a time."""
from collections import defaultdict
from pathlib import Path
import csv
import gzip
import subprocess
import sys
import tempfile
from focus import read, loc
from tevox_relic import BLAST, Hit, convert


def build(fly, genome, prefix):
    bed = defaultdict(list)
    with (fly/(genome+'.bed')).open() as f:
        for line in f:
            c, a, b, key, _, strand, family, kind = line.split()
            bed[c].append((int(a), int(b), key, strand, family, kind))
    n = bases = 0
    cmd = ['makeblastdb', '-dbtype', 'nucl', '-blastdb_version', '4',
           '-in', '-', '-title', genome, '-out', str(prefix)]
    lookup = {}
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, text=True, stdout=subprocess.DEVNULL) as p:
        for c, dna in loc.fasta_records(fly/(genome+'.fa')):
            for a, b, key, strand, family, kind in bed.pop(c, []):
                if strand not in ('+', '-') or key in lookup or not 0 <= a < b <= len(dna):
                    raise ValueError(key)
                lookup[key] = (genome, c, a, b, strand, family, kind)
                seq = dna[a:b].decode()
                if strand == '-':
                    seq = seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                print('>'+key, seq, file=p.stdin, sep='\n')
                n += 1
                bases += b-a
        p.stdin.close()
        if p.wait() or bed:
            raise ValueError(genome)
    return lookup, n, bases


def main(fly, genome, out):
    with tempfile.TemporaryDirectory() as tmp, gzip.open(out/'copies.tsv.gz', 'wt') as dest, \
            (out/'copies_counts.tsv').open('w') as totals:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        writer.writerow((*Hit._fields, 'evalue', 'identity', 'assembly', 'contig',
                         'start', 'end', 'orientation', 'name', 'classification'))
        print('assembly', 'records', 'bases', 'hits', sep='\t', file=totals)
        core = Path(tmp)/'core.fa'
        with core.open('w') as f:
            for arm in ((genome, genome/'rescue') if (genome/'rescue').exists() else (genome,)):
                for r in read(arm/'alleles.tsv'):
                    print('>'+r['locus_id']+'.'+r['sample'], r['body'], sep='\n', file=f)
        for name in ('droYak2', 'droEre1', 'dm6', 'droSim1', 'droSec1', 'droAna2'):
            with tempfile.TemporaryDirectory(dir=tmp) as db:
                prefix = Path(db)/name
                lookup, n, bases = build(fly, name, prefix)
                cmd = ['blastn', '-task', 'blastn', '-db', str(prefix), '-dbsize', '105118943',
                       '-query', str(core), '-word_size', '11', '-dust', 'yes',
                       '-soft_masking', 'true', '-reward', '1', '-penalty', '-1',
                       '-gapopen', '3', '-gapextend', '2', '-evalue', '1e-6',
                       '-max_target_seqs', '100', '-max_hsps', '2', '-outfmt', BLAST]
                hits = 0
                with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
                    for row in csv.reader(p.stdout, delimiter='\t'):
                        writer.writerow((*convert(row), row[8], row[9], *lookup[row[1]]))
                        hits += 1
                    if p.wait():
                        raise RuntimeError(name)
                print(name, n, bases, hits, sep='\t', file=totals, flush=True)


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))

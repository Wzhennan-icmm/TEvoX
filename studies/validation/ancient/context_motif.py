"""Exploratory follow-up of dispersed short matches in the DereRS2 assembly."""
import argparse
import csv
import gzip
import hashlib
import random
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from context import FIELDS, RELATIVES, read_fasta, shuffled, write
from polarity_score import trace

OPTIONS = ('-task blastn -word_size 7 -dust no -reward 2 -penalty -3 '
           '-gapopen 5 -gapextend 2 -evalue 1 -num_threads 1').split()
REFERENCE = 'GCF_003286155.1'
FAMILY = 'Dere.d15genomes.TE_00000511#DNA/TcMar-Tc1'
# Observed HSP locations chosen after the screen, zero-based half-open.
WINDOWS = [('A','NW_020825217.1',574242,574275),
           ('B','NW_020825207.1',16010035,16010068),
           ('P09','NW_020825198.1',6925781,6926020)]
FLANK = 2000


def compare(rows):
    scores = defaultdict(dict)
    for row in rows:
        source, index = row[0].rsplit('_',1)
        scores[source][int(index)] = max(scores[source].get(int(index),0),float(row[8]))
    return scores


def projected(hits, distal, raw, dest):
    """Query one representative per corroborated sister interval, never impute a call."""
    with distal.open() as f:
        states = {row['id']:row for row in csv.DictReader(f, delimiter='\t')}
    reps = max(int(key.rsplit('_',1)[1]) for key in read_fasta(raw/'queries.fa'))
    manifest = []
    for genome in RELATIVES:
        found = {}
        with gzip.open(hits/(genome+'.tsv.gz'),'rt') as f:
            for row in csv.reader(f,delimiter='\t'):
                lid, side, mode = row[0].split('.')
                if mode != 'full' or lid not in ('P07','P09','P10') or states[lid][genome]!='F':
                    continue
                region = trace(row)
                if region is None or lid in found and found[lid][0]['bits'] >= region['bits']:
                    continue
                offset = (region['start']-int(row[5])+1 if region['strand']=='+'
                          else int(row[5])-region['end'])
                size = region['end']-region['start']
                seq = row[10].replace('-','').upper()[offset:offset+size]
                if len(seq)!=size or set(seq)-set('ACGT'):
                    raise ValueError(row[0])
                found[lid] = region, side, seq
        for lid in ('P07','P09','P10'):
            if states[lid][genome]!='F':
                continue
            r,side,seq = found[lid]
            name = lid+'_'+genome
            manifest.append([name,side,r['contig'],r['start'],r['end'],r['strand'],
                             len(seq),hashlib.sha256(seq.encode()).hexdigest()])
            rng = random.Random('tevox.context.'+name)
            for i in range(reps+1):
                yield name+'_'+str(i), shuffled(seq,rng) if i else seq
    write(dest/'projected.tsv','source template contig start end strand length sha256',manifest)


def relaxed(queries, library, dest):
    # Retrieve both query and control scores against the same full database.
    proc = subprocess.run(['blastn','-query',str(queries),'-db',str(library/'db'),
                           '-outfmt','6 '+FIELDS]+OPTIONS,capture_output=True,text=True,check=True)
    rows = list(csv.reader(proc.stdout.splitlines(), delimiter='\t'))
    write(dest/'library.tsv',FIELDS,rows)
    scores = compare(rows)
    summary = []
    with queries.open() as f:
        ids = {s[1:].strip() for s in f if s.startswith('>')}
    for key in sorted({s.rsplit('_',1)[0] for s in ids}):
        observed = scores[key].get(0,0)
        controls = [scores[key].get(int(i.rsplit('_',1)[1]),0) for i in ids
                    if i.startswith(key+'_') and i != key+'_0']
        summary.append([key,observed,max(controls),sum(x >= observed for x in controls),
                        len(controls)])
    write(dest/'library_comparison.tsv','source best_bits max_null ge_null n_null',summary)


def windows(genomes, library, raw, dest):
    assembly, = genomes.glob(REFERENCE+'*.fa')
    genome = read_fasta(assembly)
    seqs = {key:genome[chrom][a-FLANK:b+FLANK] for key,chrom,a,b in WINDOWS}
    seqs[FAMILY] = read_fasta(library/'library.fa')[FAMILY]
    for name,seq in read_fasta(raw/'queries.fa').items():
        if name.startswith('P09_') and name.endswith('_0'):
            seqs[name] = seq
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        fasta = Path(tmp)/'windows.fa'
        with fasta.open('xb') as f:
            for key,seq in seqs.items():
                f.write(b'>'+key.encode()+b'\n'+seq+b'\n')
        proc = subprocess.run(['blastn','-query',str(fasta),'-subject',str(fasta),
                               '-outfmt','6 '+FIELDS]+OPTIONS,capture_output=True,text=True,check=True)
    output = []
    for row in csv.reader(proc.stdout.splitlines(),delimiter='\t'):
        if row[0] == row[1] or row[0] not in ('A','B','P09'):
            continue
        a,b = int(row[2])-1,int(row[3])
        width = len(seqs[row[0]])-2*FLANK
        overlap = max(0,min(b,FLANK+width)-max(a,FLANK))
        if overlap:
            output.append([*row,overlap,max(0,FLANK-a),max(0,b-FLANK-width)])
    write(dest/'windows.tsv',FIELDS+' overlap left_span right_span',output)


def annotation(genomes, tables, dest):
    """Look for direct RepeatMasker annotation of the HSPs, separately from proximity."""
    sources = defaultdict(list)
    with (tables/'observed.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['target'] != REFERENCE or row['excluded'] != '0':
                continue
            lo, hi = sorted((int(row['sstart']),int(row['send'])))
            sources[row['sseqid']].append((row['qseqid'],lo-1,hi))
    matches = defaultdict(list)
    rm, = genomes.glob(REFERENCE+'*rm.out.gz')
    with gzip.open(rm, 'rt') as f:
        for line in f:
            fields = line.split()
            if not fields or not fields[0].isdigit() or fields[4] not in sources:
                continue
            chrom, start, end = fields[4], int(fields[5])-1, int(fields[6])
            for key,lo,hi in sources[chrom]:
                overlap = min(hi,end)-max(lo,start)
                if overlap > 0:
                    matches[key,chrom,lo,hi].append(fields[9])
    outputs = []
    for chrom, hits in sorted(sources.items()):
        for key,lo,hi in sorted(hits):
            outputs.append([key,chrom,lo,hi,','.join(matches[key,chrom,lo,hi]) or '.'])
    write(dest/'repeats.tsv','source contig start end direct_overlap',outputs)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('genomes','library','raw','tables','hits','distal','output'):
        p.add_argument('--'+key,type=Path,required=True)
    args = p.parse_args()
    args.output.mkdir()
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        query = Path(tmp)/'queries.fa'
        with query.open('x') as f:
            f.write((args.raw/'queries.fa').read_text())
            for name,seq in projected(args.hits,args.distal,args.raw,args.output):
                print('>'+name,seq,sep='\n',file=f)
        relaxed(query,args.library,args.output)
    windows(args.genomes,args.library,args.raw,args.output)
    annotation(args.genomes,args.tables,args.output)

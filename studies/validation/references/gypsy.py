#!/usr/bin/env python3
"""Post hoc inspection of P03 in Gypsy, preserving ambiguous projections as unknown."""
import argparse
import csv
import gzip
from hashlib import sha256
import json
import re
from pathlib import Path
import subprocess

# Preselected by the provisional primary hit of each 1.2 kb flank. These
# positions do not pass the ambiguity filter. Reverse windows orient Gypsy
# in the same direction throughout. Sim and Sec are the original gap calls.
REGIONS = [
    ('Dyak2','droYak2','chr2L',21841907,21842014,'+'),
    ('DyakC','GCF_016746365.2','NC_052527.2',26051849,26051956,'+'),
    ('DyakA','GCA_047112585.1','CM105142.1',25912322,25912429,'+'),
    ('Dere1','droEre1','scaffold_4929',24700121,24700228,'-'),
    ('DereC','GCF_003286155.1','NW_020825213.1',722949,723056,'+'),
    ('DereA','GCA_047116545.1','CM120427.1',24966458,24966565,'-'),
    ('Sim1','droSim1','chr2h_random',129005,129011,'+'),
    ('Sim2','droSim1','chr2h_random',206829,206835,'-'),
    ('Sec','droSec1','super_582',9187,9195,'-')]
LIBRARY = ['Dere.GCF_003286155.TE_00000550_INT#LTR/Gypsy', 'Dere.droEre1.TE_00000110#LTR/Gypsy']
BLAST_FIELDS = 'qseqid sseqid qstart qend sstart send pident length bitscore evalue'
MAP = '-x asm20 -k13 -w7 -m40 -n3 -s45 -p0.3 -N250 -c --eqx'.split()


def read(path, name):
    active = False
    chunks = []
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if active:
                    break
                active = line[1:].split()[0] == name
            elif active:
                chunks.append(line.strip().upper())
    if not chunks:
        raise ValueError(f'missing {name} in {path}')
    return ''.join(chunks)


def fasta(path, items):
    with path.open('x') as f:
        for name, seq in items.items():
            print('>'+name, seq, file=f, sep='\n')


def inputs(args, files):
    dest = args.output
    regions, refs, queries, rows = {}, {}, {}, []
    with (dest/'windows.tsv').open('x') as window:
        print('name assembly contig strand window_start window_end gap_start gap_end '
              'element_start element_end left4 right4'.replace(' ','\t'), file=window)
        for key, genome, contig, a, b, sign in REGIONS:
            seq = read(files[genome], contig)
            x, y = max(0, a-12000), min(len(seq), b+12000)
            segment = seq[x:y]
            if sign == '-':
                segment = segment.translate(str.maketrans('ATCG','TAGC'))[::-1]
            regions[key] = segment
            record = [key,genome,contig,sign,x,y,a,b]
            if key.startswith('D'):
                if (a-x, y-b, b-a) != (12000, 12000, 107):
                    raise ValueError('unexpected window')
                # Hand-inspected repeat edges on oriented local windows.
                # DereC comes directly from RepeatMasker. Dyak endpoints
                # were chosen using the two Dere terminal repeat alignments.
                if key.startswith('Dere'):
                    lo, hi = 11037, 18751 if key == 'Dere1' else 18752
                else:
                    lo, hi = 11063, 18581
                left, right = (x+lo, x+hi) if sign == '+' else (y-hi, y-lo)
                record.extend((left,right,segment[lo-4:lo],segment[hi:hi+4]))
                if key.endswith('C'):
                    for part, i, j in [('L',lo-1500,lo),('R',hi,hi+1500),('TE',lo,hi),
                                       ('Cut',12000,12107),('site',lo-600,hi+600)]:
                        queries[key+'_'+part] = segment[i:j]
            else:
                record.extend(['.']*4)
            print(*record, sep='\t', file=window)
    rm, = args.genomes.glob('GCF_003286155.1*_rm.out.gz')
    with gzip.open(rm,'rt') as f:
        for line in f:
            tokens = line.split()
            if (len(tokens) >= 15 and tokens[4] == 'NW_020825213.1'
                    and int(tokens[5]) <= 729702 and int(tokens[6]) >= 721986):
                rows.append(tokens)
    if not any(r[5:7] == ['721987','729701'] and r[9] == 'Gypsy-10_DSim-I' for r in rows):
        raise ValueError('RepeatMasker interval not reproduced')
    with (dest/'repeatmasker.tsv').open('x', newline='') as f:
        csv.writer(f, delimiter='\t', lineterminator='\n').writerows(rows)
    refs['full'] = queries['DereC_TE']
    for name in LIBRARY:
        refs[name] = read(args.library, name)
    fasta(dest/'loc.fa', regions)
    fasta(dest/'refs.fa', refs)
    fasta(dest/'arms.fa', queries)


def blast(args):
    for name, file in [('refs','local.tsv'), ('arms','arms.tsv')]:
        with (args.output/file).open('x') as out:
            subprocess.run([args.blastn, '-query', args.output/(name+'.fa'), '-subject', args.output/'loc.fa',
                            '-task','blastn','-word_size','11','-evalue','1e-10',
                            '-outfmt','6 '+BLAST_FIELDS], stdout=out, check=True)


def gap_trace(dest):
    """Locate the archived noncarrier gap positions inside whole-element alignments."""
    with (dest/'gaps.tsv').open('x') as f:
        print('target','query','contig','start','end','strand','mapq','cut','te_start','te_end',
              'size','aligned_before','aligned_after',sep='\t',file=f)
        for key, genome, contig, cut, *_ in REGIONS:
            if key.startswith('D'):
                continue
            with (dest/(genome+'.paf')).open() as stream:
                for r in csv.reader(stream, delimiter='\t'):
                    if not (r[0].endswith('_TE') and r[5] == contig and int(r[7]) <= cut <= int(r[8])):
                        continue
                    sign = 1 if r[4] == '+' else -1
                    q, t = int(r[2] if sign == 1 else r[3]), int(r[7])
                    cigar, = [x[5:] for x in r[12:] if x.startswith('cg:Z:')]
                    for n, code in re.findall(r'(\d+)([=XID])', cigar):
                        prev, length = q, int(n)
                        if code != 'D':
                            q += length*sign
                        if code != 'I':
                            t += length
                        elif t == cut:
                            a, b = sorted((prev,q))
                            print(key,r[0],contig,r[7],r[8],r[4],r[11],cut,a,b,length,
                                  a-int(r[2]),int(r[3])-b,sep='\t',file=f)
                    if t != int(r[8]) or q != int(r[3] if sign == 1 else r[2]):
                        raise ValueError('PAF and CIGAR disagree')


def summarize(dest, files):
    """Collapse overlapping hits on each target separately, without asserting orthology."""
    with (dest/'copies.tsv').open('x') as out, (dest/'outer.tsv').open('x') as joined:
        print('assembly','query','passing_hits','nonoverlap_regions',sep='\t',file=out)
        print('assembly','query','contig','start','end','strand','mapq','left_ext','right_ext',
              'matches','alignment_columns',sep='\t',file=joined)
        for genome, path in files.items():
            rows = {}
            with (dest/(path.stem+'.paf')).open() as f:
                for r in csv.reader(f, delimiter='\t'):
                    query = r[0]
                    qlen, x, y = map(int, r[1:4])
                    chrom = r[5]
                    a,b,matches,cols,mq = map(int, r[7:12])
                    if query.endswith('_site') and 'tp:A:P' in r and (y-x) >= .8*qlen:
                        print(genome,query,chrom,a,b,r[4],mq,max(0,600-x),max(0,y-qlen+600),
                              matches,cols,sep='\t',file=joined)
                    passing = (y-x) >= .8*qlen and matches >= .9*cols
                    if passing:
                        rows.setdefault(query,[]).append((chrom,a,b))
            for key in ('DyakC','DereC'):
                for part in ('L','R','TE','Cut'):
                    name = key+'_'+part
                    hits = rows.get(name,[])
                    prev, end, count = None, 0, 0
                    for chrom,a,b in sorted(hits):
                        if prev != chrom or a >= end:
                            count += 1
                            end = b
                        prev, end = chrom, max(end,b)
                    print(genome,name,len(hits),count,sep='\t',file=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ('fly','genomes','library','output'):
        parser.add_argument('--'+opt, required=True, type=Path)
    parser.add_argument('--minimap2', default='minimap2')
    parser.add_argument('--blastn', default='blastn')
    args = parser.parse_args()
    files = {}
    for _, genome, *_ in REGIONS:
        if genome.startswith('GC'):
            path, = args.genomes.glob(genome+'*.fa')
        else:
            path = args.fly/(genome+'.fa')
        files[genome] = path
    out = args.output
    out.mkdir(parents=True)
    inputs(args, files)
    blast(args)
    for path in files.values():
        with (out/(path.stem+'.paf')).open('x') as p, (out/(path.stem+'.log')).open('x') as log:
            subprocess.run([args.minimap2,*MAP,'-t2',path,out/'arms.fa'],check=True,stdout=p,stderr=log)
    summarize(out, files)
    gap_trace(out)
    hashes = {f.name: sha256(f.read_bytes()).hexdigest() for f in [*files.values(),args.library]}
    (out/'inputs.json').write_text(json.dumps(hashes,indent=2,sort_keys=True)+'\n')


if __name__ == '__main__':
    main()

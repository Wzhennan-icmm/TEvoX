"""Screen verified projections against the public Gebert chromosome-level annotations."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import re

from library import checked, emit, fasta, read

SAMPLES = {'Dyak.GCA_047112585':'yakuba', 'Dere.GCA_047116545':'erecta'}
ELEMENT = {'X':'A','2L':'B','2R':'C','3L':'D','3R':'E','4':'F'}


def alignments(annotation):
    with gzip.open(annotation, 'rt') as f:
        for line in f:
            r = line.split()
            if not r or not r[0].isdigit():
                continue
            c = r[4]
            a, b = int(r[5])-1, int(r[6])
            length = b+int(r[7].strip('()'))
            yield c, a, b, length, r[9], r[10]


def regions(directory, species, assembly, out):
    prefix = 'D.'+species
    transposons = directory/'TE_annotation'/(prefix+'.hic_scaffolds_final.fa.out.gz')
    genes = directory/'Gene_annotation'/(prefix+'.hic_scaffolds_final.gff.gz')
    tandem = directory/'TR_annotation'/(prefix+'.array.summaries.csv.gz')
    dna = fasta(assembly)
    mapping, lengths, intervals = {}, {}, defaultdict(list)
    with assembly.open() as f:
        for line in f:
            if line.startswith('>') and ' chromosome ' in line:
                chrom = line.split(' chromosome ')[1].split(',')[0]
                if 'Drosophila '+species+' ' not in line:
                    raise ValueError('wrong assembly')
                mapping[line[1:].split()[0]] = ELEMENT[chrom]
    if sorted(mapping.values()) != sorted(ELEMENT.values()):
        raise ValueError('missing, repeated, or unrecognized chromosome')
    for c, a, b, n, repeat, family in alignments(transposons):
        if c in ELEMENT.values():
            if lengths.setdefault(c,n) != n or not 0 <= a < b <= n:
                raise ValueError('inconsistent RepeatMasker coordinates')
            intervals[c].append((a,b,'TE',repeat+'#'+family))
    for ctg, c in sorted(mapping.items()):
        if len(dna[ctg]) != lengths[c]:
            raise ValueError('chromosome size mismatch')
        out.append([species,ctg,c,len(dna[ctg]),lengths[c]])
    with gzip.open(genes, 'rt') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            r = line.rstrip().split('\t')
            if r[0] in lengths and r[2] in {'gene','exon','CDS'}:
                feature = re.search('(?:^|;)(?:ID|Parent)=([^;]+)',r[8]).group(1)
                intervals[r[0]].append((int(r[3])-1,int(r[4]),r[2],feature))
    with gzip.open(tandem, 'rt') as f:
        for r in csv.DictReader(f):
            if r['name'] in lengths:
                intervals[r['name']].append((int(r['start']),int(r['end'])+1,'TR',r['']))
    return dna,mapping,intervals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ['sources','assemblies','projections','projected','output']:
        p.add_argument('--'+arg,type=Path,required=True)
    args = p.parse_args()
    list(checked(args.sources,False))
    queries = fasta(args.projected)
    lengths, rows, details = [], [], []
    for sample,species in SAMPLES.items():
        assembly, = args.assemblies.glob(sample.split('.')[1]+'.*.fa')
        dna, mapping, intervals = regions(args.sources/'30_fly_genomes/Annotations',species,
                                           assembly,lengths)
        for r in read(args.projections):
            if r['sample'] != sample:
                continue
            lid = r['locus_id']
            key = lid+'.'+sample
            if r['status'] != 'PASS':
                if key in queries:
                    raise ValueError('nonpassing sequence')
                rows.append([lid,sample,r['status'],'.','.','.','.']+['.']*5)
                continue
            ctg = r['contig']
            a, b = int(r['start']),int(r['end'])
            seq = dna[ctg][a:b]
            if r['strand']=='-':
                seq = seq.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
            if seq != queries[key] or len(seq) != b-a:
                raise ValueError('inconsistent coordinates '+key)
            element = mapping.get(ctg)
            if not element:
                rows.append([lid,sample,'UNPLACED',ctg,'.',a,b]+['.']*5)
                continue
            overlap = {k:set() for k in ['TE','TR','gene','exon','CDS']}
            for x, y, k, name in intervals[element]:
                if x < b and y > a:
                    lo, hi = max(a,x), min(b,y)
                    overlap[k].update(range(lo,hi))
                    details.append([lid,sample,ctg,a,b,k,name,x,y,hi-lo])
            rows.append([lid,sample,'CHECKED',ctg,element,a,b,*map(len,overlap.values())])
        del dna
    args.output.mkdir(parents=True)
    emit(args.output/'chromosomes.tsv', ['species','contig','element','assembly','annotation'],lengths)
    emit(args.output/'overlaps.tsv',
         'locus_id sample status contig element start end TE_bp TR_bp gene_bp exon_bp CDS_bp'.split(), rows)
    emit(args.output/'features.tsv',
         'locus_id sample contig start end type name region_start region_end overlap_bp'.split(),details)


if __name__ == '__main__':
    main()

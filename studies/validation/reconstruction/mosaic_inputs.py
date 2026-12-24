"""Collect oriented long alleles from the alpha.14 primary calls only."""
import csv
import hashlib
from pathlib import Path
import sys
from collections import defaultdict, Counter
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_denovo import fasta, region, write
from tevox_relic import VETO


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def inputs(v, fly, outer, out):
    t = v/'trees/both_strict'
    keep = {r['locus_id'] for r in read(t/'fit/loci.tsv') if r['unique_clade']=='droEre1,droYak2'}
    assert len(keep)==17
    coords = defaultdict(list)
    tags = {}
    groups = {r['genome_id']:r['group_id'] for r in read(v/'inputs/groups.tsv')}
    groups.update(dict.fromkeys(['dm6','droSim1','droSec1'],'melanogaster'))
    groups.update(dict.fromkeys(['droEre1','orena'],'erecta'))
    groups.update(dict.fromkeys(['droYak2','teissieri','santomea'],'yakuba'))

    def add(row, tag):
        k, g = row['locus_id'],row['genome_id']
        a,b = int(row['start']),int(row['end'])
        if b == a or row.get('state','F') != 'F' or row.get('mask','.') != '.':
            return
        if k in keep and g in ('droEre1','droYak2'):
            raise ValueError('positive target carrier at short marker')
        coords[g].append((k,row['contig'],a,b,row['strand']))
        tags[k] = tag

    for table in ['templates','seeds','calls']:
        for r in read(t/(table+'.tsv')):
            if r['locus_id'] in keep:
                add(r,'S')
    for file in ['indels/templates.tsv','indels/reciprocal/calls.tsv','long/calls.tsv']:
        for r in read(v/file):
            add(r,'U')
    for r in read(v/'indels/all/positions.tsv'):
        if r['locus_id']=='U000885':
            add(r,'single')
    for r in read(v/'indels/long/all/positions.tsv'):
        add(r,'split')
    # The prior two-probe copy scan used forward coordinates on both
    # genomes. Recover relative strand from the exact original gap pair.
    strands = {r['locus_id']:r['relative'] for r in read(Path(__file__).with_name('mosaic-strands.tsv'))}
    for r in read(v/'denovo/positions/old.tsv'):
        if r['genome_id']=='droEre1':
            r['strand'] = strands[r['locus_id']]
        add(r,'old')
    counts = Counter(tags.values())
    if counts != dict(S=17,U=270,single=1,split=10,old=134):
        raise ValueError(counts)
    alleles, manifest = [], []
    for g in sorted(coords):
        file = fly/(g+'.fa')
        dna = fasta(file if file.exists() else outer/(g+'.fa.gz'))
        print(g,len(coords[g]),flush=True)
        for k,c,a,b,z in coords[g]:
            body = region(dna,c,a,b,z)
            if min(a,len(dna[c])-b)<120:
                raise ValueError((k,g,a,b))
            both = region(dna,c,a-120,b+120,z)
            if both[120:-120] != body:
                raise ValueError('wrong orientation')
            left, right = both[:120],both[-120:]
            alleles.append((k,g,groups[g],left,body,right))
            manifest.append((k,tags[k],g,groups[g],c,a,b,z,hashlib.sha256(both.encode()).hexdigest()))
        del dna
    write(out/'alleles.tsv','locus_id sample group left body right'.split(),sorted(alleles))
    write(out/'positions.tsv','locus_id panel sample group contig start end strand digest'.split(),sorted(manifest))


def library(lib, curated, excluded, out):
    for ext, digest in [('fa','8dff7f6c25b357d64184f232eff7e533058492ca7b118a06dac7d54bce13a922'),
                        ('gff','e68526fca03e23b73869f56779dbd49aeef092de6c4d760339d24d4174e15e42')]:
        if hashlib.sha256((curated/('transposon_sequence_set.'+ext)).read_bytes()).hexdigest() != digest:
            raise ValueError('curated set mismatch')
    refs = fasta(lib)
    extra = fasta(curated/'transposon_sequence_set.fa')
    if len(refs)!=5126 or len(extra)!=180 or refs.keys() & extra.keys():
        raise ValueError('library mismatch')
    veto = set(excluded.read_text().splitlines())
    if len(veto)!=116 or not veto <= refs.keys():
        raise ValueError('original veto mismatch')
    refs.update(extra)
    labels = {}
    for line in (curated/'transposon_sequence_set.gff').read_text().splitlines():
        if line and not line.startswith('#'):
            cols = line.split('\t')
            meta = dict(a.split('=',1) for a in cols[8].split(';') if '=' in a)
            if meta.get('ID')==cols[0]:
                labels[cols[0]]=meta.get('name','.')
    for k in extra.keys() - labels.keys():
        labels[k] = "."
        veto.add(k)
    veto.update(k for k,v in labels.items() if VETO.search(v))
    with (out/'library.fa').open('wb') as f:
        for k,seq in refs.items():
            f.write(b'>'+k.encode()+b'\n'+seq+b'\n')
    write(out/'curated.tsv',['ref','name'],sorted(labels.items()))
    (out/'exclude.txt').write_text(''.join(k+'\n' for k in sorted(veto)))


if __name__=='__main__':
    v,fly,outer,lib,curated,excluded,out = map(Path,sys.argv[1:])
    out.mkdir()
    library(lib,curated,excluded,out)
    inputs(v,fly,outer,out)

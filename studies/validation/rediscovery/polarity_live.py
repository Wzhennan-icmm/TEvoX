"""External F/J checks on both carriers for every genome nomination."""
from pathlib import Path
from collections import defaultdict
import tempfile
import subprocess
import gzip
import csv
import sys
from focus import ASSEMBLIES, loc, read
from polarity import NEAR, OUTSIDE

FLANK = 1200


def probes(genome, refs, query):
    sizes = {}
    with gzip.open(query,'wt',compresslevel=1) as f:
        for name, species in (('yakGCA','yakuba'),('ereGCA','erecta')):
            by_chrom = defaultdict(list)
            for d in (genome,genome/'rescue',genome/'one'):
                for r in read(d/'coords.tsv'):
                    if r['sample']==species:
                        by_chrom[r['contig']].append(r)
            for contig, dna in loc.fasta_records(next(refs.glob(ASSEMBLIES[name]+'*.fna.gz'))):
                for r in by_chrom.pop(contig,[]):
                    a,b = int(r['start']),int(r['end'])
                    seq = dna[max(0,a-FLANK):b+FLANK].decode()
                    if len(seq)!=2*FLANK+b-a or set(seq)-set('ACGT'):
                        continue
                    if r['strand']=='-':
                        seq = seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
                    for mode, probe in [('F',seq),('J',seq[:FLANK]+seq[-FLANK:])]:
                        q = '.'.join([r['locus_id'],species,mode])
                        print('>'+q,probe,sep='\n',file=f)
                        sizes[q] = b-a
            if by_chrom:
                raise ValueError(name)
    return sizes


def run(base, genome, dest, targets=None):
    dest.mkdir()
    with tempfile.TemporaryDirectory() as tmp:
        query = Path(tmp)/'probes.fa.gz'
        sizes = probes(genome,base/'a9/genomes',query)
        for t in targets or (NEAR+OUTSIDE):
            if t not in NEAR+OUTSIDE:
                raise ValueError(t)
            if t in NEAR or t=='droAna2':
                fa = base/'fly'/(t+'.fa')
            elif t in ('rhopaloa','kikkawai','elegans'):
                fa = base/'a15/genomes'/(('elegans2' if t=='elegans' else t)+'.fa.gz')
            else:
                fa = base/'a9/polarity'/(t+'.fa.gz')
            cmd = ['minimap2','-cx','asm20','-k13','-w7','--eqx','-p0.4','-N20','-t1',str(fa),str(query)]
            by_chrom = defaultdict(list)
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as p:
                for r in csv.reader(p.stdout,delimiter='\t'):
                    k,g,m = r[0].split('.')
                    n = sizes[r[0]]
                    h = loc.trace(r,n if m=='F' else 0,n,FLANK)
                    if h:
                        by_chrom[h['contig']].append(dict(locus_id=k,source=g,run=m,**h))
                if p.wait():
                    raise RuntimeError(t)
            with gzip.open(dest/(t+'.tsv.gz'),'wt') as f:
                w = csv.DictWriter(f,fieldnames=['locus_id',*loc.HIT_COLUMNS,'masked'],
                                   delimiter='\t',lineterminator='\n',restval='.')
                w.writeheader()
                for c, dna in loc.fasta_records(fa):
                    for h in by_chrom.pop(c,[]):
                        a,b = h['start'],h['end']
                        masked = (None in (a,b) or a<120 or b+120>len(dna) or b<a or
                                  bool(set(dna[a-120:b+120])-set(b'ACGT')))
                        w.writerow(dict(h,masked=int(masked)))
                if by_chrom:
                    raise ValueError(t)
            print(t,flush=True)


if __name__ == '__main__':
    run(*map(Path,sys.argv[1:4]),targets=sys.argv[4:])

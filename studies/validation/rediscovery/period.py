"""Report short periodic matches that a dinucleotide null model can miss."""
from pathlib import Path
import sys
from focus import read, write
from tevox_ultrashort import fasta


def period(seq):
    # At least three units. Ns are never concordant.
    return max(((sum(a==b and a in 'ACGT' for a,b in zip(seq,seq[t:]))/(len(seq)-t),-t)
                for t in range(1,min(12,len(seq)//3)+1)),default=(0,0))


def measure(genome, library, summary, out):
    refs = dict(fasta(library))
    top = {r['locus_id']:r for r in read(summary)}
    rows = []
    for d in (genome,genome/'rescue',genome/'one'):
        for r in read(d/'alleles.tsv'):
            k = r['locus_id']
            score, lag = period(r['body'])
            z = top.get(k)
            if z and z['reference']!='.':
                hit = refs[z['reference']][int(z['rs']):int(z['re'])]
                h, p = period(hit)
            else:
                h, p = 0, 0
            rows.append((k,r['sample'],-lag,round(score,6),-p,round(h,6)))
    write(out,'locus_id sample period agreement ref_period ref_agreement'.split(),rows)


if __name__ == '__main__':
    measure(*map(Path,sys.argv[1:]))

"""Collect passed reciprocal coordinates without replacing failures with absences."""
import argparse
from pathlib import Path

from library import candidates, emit, fasta, read


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--maps',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True)
    rows = []
    labels = candidates()
    samples = ('Dyak.GCA_047112585', 'Dere.GCA_047116545', 'Dyak.GCF_016746365', 'Dere.GCF_003286155')
    fields = 'contig start end strand status'.split()
    with (args.output/'projected.fa').open('xb') as out:
        for sample in samples:
            source = args.maps/sample
            records = list(read(source/'audit.tsv'))
            seqs = fasta(source/'accepted.fa')
            if [r['locus_id'] for r in records] != list(labels):
                raise ValueError('unexpected or missing query')
            if set(seqs) != {r['locus_id'] for r in records if r['status']=='PASS'}:
                raise ValueError('unmatched sequences')
            for r in records:
                k = r['locus_id']
                sp = sample[1:4]
                for col in fields[:3]:
                    if labels[k][sp+'_'+col] != r['source_'+col]:
                        raise ValueError('source coordinate mismatch')
                rows.append([k,sample,*(r[col] for col in fields)])
                if r['status']=='PASS':
                    out.write(b'>'+(k+'.'+sample).encode()+b'\n'+seqs[k]+b'\n')
    emit(args.output/'projections.tsv',['locus_id','sample',*fields],rows)


if __name__=='__main__':
    main()

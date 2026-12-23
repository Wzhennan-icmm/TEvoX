"""Prepare the complete alpha.12 shared-reference copy panel."""
from argparse import ArgumentParser
import csv
from pathlib import Path


def prepare(folder, output):
    output.mkdir(parents=True)
    with (folder/'family/loci.tsv').open() as f:
        loci = [r for r in csv.DictReader(f,delimiter='\t') if r['status'] in ('TWO_LABELS','ONE_LABEL')]
    with (folder/'anchor.tsv').open() as f:
        leads = {r['locus_id'] for r in csv.DictReader(f,delimiter='\t') if r['status']=='BOTH_SIDES'}
    if len(loci)!=289 or sum(r['locus_id'] in leads for r in loci)!=24:
        raise ValueError('need all 289 reference hits and 24 host leads')
    with (output/'panel.tsv').open('x') as f:
        print('locus_id','family','labels','host',sep='\t',file=f)
        for r in loci:
            print(r['locus_id'],r['family'],r['status'],int(r['locus_id'] in leads),sep='\t',file=f)
    for g in ['droYak2','droEre1']:
        with (output/(g+'.bed')).open('x') as f:
            for r in loci:
                print(*(r[g+'_'+k] for k in ['contig','start','end']),r['locus_id'],sep='\t',file=f)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    prepare(**vars(p.parse_args()))

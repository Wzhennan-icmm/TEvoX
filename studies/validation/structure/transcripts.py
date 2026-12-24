"""Measure spliced transcript evidence on the fixed fly assemblies."""
import os
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_transcripts import (CHECK,CMD,FIELDS,MODELS,RAW,annotate,build_transcripts,
                               intervals,measure,parse,pieces,read,score,write)

ASMS = {'yakuba':'GCF_016746365.2_Prin_Dyak_Tai18E2_2.1','erecta':'GCF_003286155.1_DereRS2'}


def inputs(genomes,species):
    name=ASMS[species]
    return species,genomes/(name+'.fa'),genomes/(name+'_genomic.gff.gz')


def build(genomes,species):
    return build_transcripts(*inputs(genomes,species))


def live(scratch,out):
    library=scratch/'a15/mosaic/raw3/library.fa'
    hosts=[inputs(scratch/'a9/genomes',s) for s in ASMS]
    bundle=out/'bundle'
    measure(library,hosts,bundle,scratch)
    if not (out/'hits.tsv.gz').exists():
        os.link(bundle/'hits.tsv.gz',out/'hits.tsv.gz')


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

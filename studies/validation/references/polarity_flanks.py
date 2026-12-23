"""Use non-overlapping distal flanks to cross-check the direct HSPs."""
import argparse
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_direct import INSET, SPAN
from tevox_verify import MAPPER
from polarity import PANEL, SOURCE, read_fasta, records
from polarity_score import TARGETS, ADDITIONAL


def write_queries(fly, priority, output):
    chosen = records(priority)
    with output.open('xb') as out:
        for s, g in SOURCE.items():
            seq = read_fasta(fly/(g+'.fa'))
            for lid, r in chosen:
                contig = seq[r[s+'_contig']]
                a, b = int(r[s+'_start'])-INSET, int(r[s+'_end'])+INSET
                for side, frag in [('L',contig[a-SPAN:a]),('R',contig[b:b+SPAN])]:
                    if len(frag) != SPAN:
                        raise ValueError('short locus')
                    out.write(f'>{lid}.{s}.{side}\n'.encode()+frag+b'\n')
            del seq


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('fly','priority','genomes','output'):
        p.add_argument('--'+name, type=Path, required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True)
    query = args.output/'outer.fa'
    write_queries(args.fly, args.priority, query)
    for species in TARGETS[6:]+TARGETS[3:6]+TARGETS[:3]+ADDITIONAL:
        genome = args.fly/(species+'.fa') if species in PANEL else args.genomes/(species+'.fa.gz')
        with (args.output/(species+'.paf')).open('x') as paf:
            subprocess.run(['minimap2',*MAPPER,'-t','1',str(genome),str(query)], stdout=paf, check=True)

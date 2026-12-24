"""Recheck all old or newly selected short markers after expanded sampling."""
import sys
from collections import defaultdict
from pathlib import Path
from compare import CLADE,read,joint
from tevox_denovo import fasta,region


def extend(base,fly,outer,new,dest):
    dest.mkdir()
    tree=base/'comparison/separate/trees/expanded_strict'
    keep=set()
    for table in (tree/'fit/loci.tsv',base/'trees/both_strict/fit/loci.tsv'):
        keep.update(r['locus_id'] for r in read(table) if r['unique_clade']==CLADE)
    groups={r['genome_id']:r['group_id'] for r in read(base/'comparison/pooled/inputs/groups.tsv')}
    groups.update(dict.fromkeys(['dm6','droSec1','droSim1'],'melanogaster'))
    coords=defaultdict(list)
    for file in ['templates','seeds','calls']:
        for r in read(tree/(file+'.tsv')):
            if r['locus_id'] in keep and r.get('mask','.')=='.' and int(r['start'])<int(r['end']):
                coords[r['genome_id']].append(r)
    data,report=[],[]
    for g,sites in sorted(coords.items()):
        path=next(f for f in [fly/(g+'.fa'),new/(g+'.fa.gz'),outer/(g+'.fa.gz')] if f.exists())
        seq=fasta(path)
        for r in sites:
            k,c,a,b,z=r['locus_id'],r['contig'],int(r['start']),int(r['end']),r['strand']
            if a<120 or len(seq[c])-b<120:
                status='EDGE'
            else:
                dna=region(seq,c,a-120,b+120,z)
                status='GAP' if set(dna)-set('ACGT') else 'OK'
                if status=='OK':
                    data.append((k,g,groups[g],dna[:120],dna[120:-120],dna[-120:]))
            report.append((k,g,groups[g],c,a,b,z,status))
        del seq
    joint.write(dest/'included.tsv','locus_id sample group contig start end strand status'.split(),sorted(report))
    joint.write(dest/'alleles.tsv','locus_id sample group left body right'.split(),sorted(data))


if __name__=='__main__':
    extend(*map(Path,sys.argv[1:]))

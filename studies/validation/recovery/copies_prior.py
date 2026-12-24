"""Recheck selected reference records against the complete RefSeq assemblies."""
from pathlib import Path
from collections import defaultdict
import subprocess,sys
from copies import table,write
from copies_coding import TARGETS
from tevox_ultrashort import fasta


def measure(base,out):
    priors={r['locus_id']:r['prior'] for r in table(base/'a16/trim/labels.tsv')
            if r['locus_id'] in ('R001713','R000259','R001486')}
    groups={r['reference']:r['family'] for r in table(base/'a17/TEvoX-validation/family/real/members.tsv')}
    lookup={r:k for k,prior in priors.items() for r,g in groups.items() if g==groups[prior]}
    library={r:s for r,s in fasta(base/'a15/mosaic/raw3/library.fa') if r in lookup}
    query=''.join('>'+k+'\n'+v+'\n' for k,v in library.items())
    rows=[]
    for g,acc in TARGETS.items():
        path=next((base/'a9/genomes').glob(acc+'*.fa'))
        args=['blastn','-task','blastn','-subject',str(path),'-word_size','11','-dust','yes',
              '-evalue','1e-18','-max_target_seqs','10000','-outfmt',
              '6 qseqid qlen qstart qend sseqid sstart send pident bitscore evalue']
        for hit in subprocess.check_output(args,input=query,text=True).splitlines():
            r,*data=hit.split()
            if int(data[2])-int(data[1])>=99:
                rows.append([lookup[r],g,r,*data])
    write(out/'reference_hits.tsv.gz',('locus_id species reference length query_start query_end contig '
                                       'target_start target_end identity bits evalue').split(),rows)


def score(src,out):
    anchor={(r['locus_id'],r['species']):r for r in table(out/'lift.tsv')}
    bins=defaultdict(list)
    for r in table(src/'reference_hits.tsv.gz'):
        k,g=r['locus_id'],r['species']
        bins[k,g,r['reference']].append(r)
    result=[]
    for (k,g,name),hits in sorted(bins.items()):
        t=anchor[k,g]
        def home(r):
            a,b=sorted([int(r[x]) for x in ('target_start','target_end')])
            return (t['contig']==r['contig'] and a-1<=int(t['core_start']) and b>=int(t['core_end']))
        def length(r):
            return int(r['query_end'])-int(r['query_start'])+1
        best=max(hits,key=lambda r:float(r['bits']))
        separate=max([length(r) for r in hits if not home(r)]+[0])
        result.append((k,g,name,int(best['length']),best['contig'],best['target_start'],best['target_end'],
                       length(best),best['identity'],int(home(best)),separate))
    write(out/'reference_summary.tsv',('locus_id species reference length contig target_start target_end '
                                       'span identity covers_core other_max_span').split(),result)


if __name__=='__main__':
    {'measure':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

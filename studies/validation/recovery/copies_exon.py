"""Post hoc check of the Copia-labelled prior against annotated nanos exons."""
from pathlib import Path
from collections import defaultdict
import sys,gzip
from copies import write,table
from copies_coding import TARGETS

TRANSCRIPTS={'XM_002096245.4','XM_001979526.3','XM_043207242.1'}
PRIOR='Dyak.GCF_000005975.TE_00000932_INT#LTR/Copia'


def measure(base,out):
    rows=[]
    for g,acc in TARGETS.items():
        with gzip.open(next((base/'a9/genomes').glob(acc+'*gff.gz')),'rt') as f:
            for line in f:
                fields=line.rstrip().split('\t')
                if len(fields)!=9 or fields[2]!='exon':
                    continue
                data=dict(q.split('=',1) for q in fields[8].split(';') if '=' in q)
                transcript=data['Parent'].split('rna-')[-1]
                if transcript in TRANSCRIPTS:
                    rows.append((g,fields[0],int(fields[3])-1,int(fields[4]),data['gene'],transcript,data['product']))
    write(out/'exons.tsv','species contig start end gene transcript product'.split(),sorted(rows))


def score(src,out):
    hits=[r for r in table(src/'reference_hits.tsv.gz') if r['reference']==PRIOR]
    result=[]
    for row in table(src/'exons.tsv'):
        for r in hits:
            if row['species']!=r['species'] or row['contig']!=r['contig']:
                continue
            a,b=int(r['target_start'])-1,int(r['target_end'])
            i,j=int(row['start']),int(row['end'])
            overlap=min(b,j)-max(a,i)
            if overlap>0:
                result.append([row['species'],row['gene'],row['transcript'],r['contig'],i,j,a,b,
                               int(r['query_start'])-1,int(r['query_end']),r['identity'],overlap])
    write(out/'exon_support.tsv',('species gene transcript contig exon_start exon_end hit_start hit_end '
                                   'ref_start ref_end identity overlap_bp').split(),sorted(result))


if __name__=='__main__':
    {'measure':measure,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

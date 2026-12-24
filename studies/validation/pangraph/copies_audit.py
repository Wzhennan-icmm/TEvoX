"""Summarize carrier coverage and record hashes of required inputs."""
from collections import defaultdict
from pathlib import Path
import sys
from copies_measure import GCA,GCF,U,assembly,read,write
from tevox_transcripts import file_digest

HEAD='panel loci records blocks outside carrier_host carrier_veto saturated clear three_outside carrier_exon_transfer carrier_annotation_context'.split()


def hashes(base,out,seed=None):
    pathset=[assembly(base,t) for t in (*GCA.values(),*GCF.values(),*U.values(),'dm6')]
    pathset.extend(base/'fly'/(t+'.bed') for t in (*U.values(),'dm6'))
    for t in GCF.values():
        pathset.append(next((base/'a9/genomes').glob(t+'*.gff.gz')))
    pathset.append(next((base/'a9/genomes').glob(GCF['erecta']+'*rm.out.gz')))
    pathset.extend(base/('a9/library/30_fly_genomes/Annotations/Gene_annotation/D.'+sp+'.hic_scaffolds_final.gff.gz') for sp in GCA)
    pathset.extend(base/f for f in ('a13/renew/te.bed','a13/renew/chromosomes.tsv',
                'a15/genomes/dm6.ncbiRefSeq.txt.gz','a16/panel.tsv','a16/ultra/raw/alleles.tsv',
                'a17/genome/coords.tsv','a17/genome/rescue/coords.tsv','a19/copies/bundle/coding/source.tsv',
                'a20/TEvoX-validation/ledger.tsv','a20/TEvoX-validation/loci.tsv',
                'a20/clean/library.fa','a20/clean/exclude.txt'))
    rows=[(str(f.relative_to(base)),file_digest(f)) for f in pathset]
    if seed:
        rows.append(('WGS/contexts.fa',file_digest(seed)))
    write(out/'sources.tsv',['input','sha256'],rows)


def report(src,out):
    records={r['sample']:r for r in read(src/'records.tsv.gz')}
    graph={x:x for x in records}
    def find(x):
        while graph[x]!=x:
            graph[x]=graph[graph[x]]
            x=graph[x]
        return x
    for e in read(src/'edges.tsv.gz'):
        a,b=find(e['sample1']),find(e['sample2'])
        graph[max(a,b)]=min(a,b)
    blocks=defaultdict(list)
    for u in records:
        blocks[find(u)].append(records[u])
    carrier={g[0]['locus_id']:g for g in blocks.values() if any(r['role']=='carrier' for r in g)}
    rows=defaultdict(lambda:[0]*(len(HEAD)-1))
    for r in read(out/'summary.tsv'):
        k=r['locus_id']
        hit=carrier[k]
        cols=[int(r[x]) for x in ('raw','blocks','independent','host','veto','saturated')]
        free=not any(cols[-3:])
        transfer=(not any(a['exon']=='1' for a in hit if a['role']=='carrier')
                  and any(a['exon']=='1' for a in hit if a['role']=='copy'))
        valid=any(a['covered']=='1' for a in hit)
        delta=[1,*cols,free,free and int(r['unflagged'])>=3,transfer,valid]
        rows[k[0]]=[a+b for a,b in zip(rows[k[0]],delta)]
    write(out/'audit.tsv',HEAD,([k,*row] for k,row in sorted(rows.items())))


if __name__=='__main__':
    if sys.argv[1]=='hashes':
        hashes(*map(Path,sys.argv[2:]))
    else:
        report(*map(Path,sys.argv[2:]))

"""Audit discovered repeats against independently annotated small RNAs."""
from pathlib import Path
import csv
import gzip
import sys
from denovo_score import table,write
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_denovo as dn


def prepare(root,fly,assemblies,out):
    with (out/'rna.fa').open('x') as f:
        for acc in ('GCF_016746365','GCF_003286155'):
            dna=dn.fasta(next(assemblies.glob(acc+'*.fa')))
            with gzip.open(next(assemblies.glob(acc+'*genomic.gff.gz')),'rt') as src:
                for r in csv.reader(src,delimiter='\t'):
                    if not r or r[0].startswith('#') or r[2] not in ('snRNA','tRNA','snoRNA','rRNA','miRNA'):
                        continue
                    attrs=dict(item.split('=',1) for item in r[8].split(';') if '=' in item)
                    name='|'.join((acc,r[2],attrs['ID'],r[0],r[3],r[4]))
                    print('>'+name,dn.region(dna,r[0],int(r[3])-1,int(r[4]),r[6]),sep='\n',file=f)
            del dna
    with (out/'review.fa').open('x') as f:
        for g in ('droYak2','droEre1'):
            dna=dn.fasta(fly/(g+'.fa'))
            for i,r in enumerate(table(root/'regions.tsv')):
                if r['genome_id']==g:
                    print('>R'+str(i),dn.region(dna,r['contig'],int(r['start']),int(r['end'])),sep='\n',file=f)
            del dna


def summarize(root,out):
    records=table(root/'regions.tsv')
    known={}
    for i,r in enumerate(records):
        known['R'+str(i)]=r['group']
    data=[]
    for mode in ('rna','library','control','gaps'):
        best={}
        with (root/(mode+'.blast.tsv')).open() as f:
            for q,t,n,a,b,c,d,bits,e,identity,length,size in csv.reader(f,delimiter='\t'):
                n,a,b,c,d,size=map(int,(n,a,b,c,d,size))
                span=abs(b-a)+1
                coverage=span/n if mode!='rna' else (abs(d-c)+1)/size
                if (float(identity)<85 or float(e)>1e-8 or coverage<.70 or span<40):
                    continue
                hit=float(bits),t,round(coverage,4),identity,span
                if q not in best or hit>best[q]:
                    best[q]=hit
        for q,(score,t,cov,ident,bp) in sorted(best.items()):
            group=known[q] if mode!='gaps' else t
            data.append([group,mode,q,t,score,cov,ident,bp])
    write(out/'homology.tsv','group type query subject bits coverage identity query_bp',sorted(data))
    for group in sorted(set(known.values())):
        rows=[r for r in data if r[0]==group]
        print(group,list(known.values()).count(group),len([r for r in rows if r[1]=='rna']),
              sorted({r[3].split('|')[1] for r in rows if r[1]=='rna'}),
              sorted({r[1] for r in rows if r[1]!='rna'}))

if __name__=='__main__':
    fn={'prepare':prepare,'summarize':summarize}[sys.argv[1]]
    fn(*map(Path,sys.argv[2:]))

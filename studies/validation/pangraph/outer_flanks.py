"""Extract 15 oriented windows and independently align each outer wing."""
from pathlib import Path
from collections import defaultdict
import subprocess
import sys
from copies_measure import read, write, assembly, fasta_records, rc

FIELDS='query start end rstart rend strand identical aligned bits'.split()


def live(base,out):
    jobs=defaultdict(list)
    root=base/'a21'
    known={r['sample']:r['strand'] for r in read(root/'seeds/bundle/nested.tsv')}
    for r in read(root/'testsites/bundle/source.tsv'):
        jobs[r['contig']].append(r)
    samples=[]
    with (out/'windows.fa').open('w') as f:
        for c,seq in fasta_records(assembly(base,'GCF_016746365.2')):
            for r in jobs.pop(c,[]):
                k=r['key']
                a,b=int(r['start']),int(r['end'])
                e={'S002410':13,'S003580':10}[r['center']]
                l,h=a-e,b+e
                x=seq[l-1000:h+1000].decode()
                if len(x)!=h-l+2000:
                    raise ValueError('clipped window')
                if known[k]=='-':
                    x=rc(x)
                for tag,s in [('W',x),('L',x[:1000]),('R',x[-1000:])]:
                    print('>'+k+tag,s,sep='\n',file=f)
                samples.append([k,c,l,h,known[k]])
    if jobs or len(samples)!=15:
        raise ValueError('wrong panel')
    write(out/'bundle/sites.tsv','key contig start end strand'.split(),samples)
    cmd=['blastn','-task','blastn','-word_size','8','-dust','no','-evalue','0.001',
         '-query',out/'windows.fa','-subject',out/'paoref.fa',
         '-outfmt','6 qseqid qstart qend sstart send nident length bitscore']
    rows=[]
    for line in subprocess.check_output(cmd,text=True).splitlines():
        k,a,b,p,q,m,n,t=line.split()
        p,q=int(p),int(q)
        rows.append([k,int(a)-1,b,min(p,q)-1,max(p,q),'+' if p<=q else '-',m,n,t])
    write(out/'bundle/local.tsv',FIELDS,rows)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))

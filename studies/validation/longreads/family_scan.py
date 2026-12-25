"""Search the independently reconstituted 212 bp family on original assemblies."""
import hashlib
import re
import gzip
from pathlib import Path
from collections import Counter,defaultdict
import subprocess
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pangraph'))
from copies_measure import read,write,rc,fasta_records,GCA,GCF,assembly

FIELDS='assembly contig qstart qend start end strand matches columns evalue score geometry'.split()
MD='assembly species file sha256'.split()


def genomes(b):
    for species in ('erecta','yakuba'):
        for acc in (GCF[species],GCA[species]):
            yield acc,species,assembly(b,acc)
    for name,species in [('droEre1','erecta'),('droYak2','yakuba'),('dm6','melanogaster'),
                         ('droSim1','simulans'),('droSec1','sechellia'),('droAna2','ananassae')]:
        yield name,species,b/'fly'/(name+'.fa')
    for name in 'orena santomea biarmipes eugracilis ficusphila suzukii takahashii elegans elegans2 rhopaloa kikkawai teissieri'.split():
        sub='a15/genomes' if name in ('elegans2','rhopaloa','kikkawai') else 'a9/polarity'
        yield name,name.rstrip('2'),b/sub/(name+'.fa.gz')


def seeds(base):
    old=base/'a21/TEvoX-validation'
    loci={r['key']:r for r in read(old/'outer/sites.tsv')}
    keep={r['key'] for r in read(old/'core/review.tsv') if r['status']!='REMOVE'}
    seqs={}
    for c,seq in fasta_records(assembly(base,GCF['yakuba'])):
        for k,r in loci.items():
            if r['contig']!=c or k not in keep:continue
            x=seq[int(r['start'])+2:int(r['end'])-2].decode()
            seqs[k]=x if r['strand']=='+' else rc(x)
    if len(seqs)!=13 or keep!=seqs.keys():raise ValueError('incomplete seed panel')
    return seqs


def project(s,ref):
    if len(s)==len(ref):return s
    if len(s)!=len(ref)-1:raise ValueError('unexpected length')
    # Enumerate every possible one-base deletion. Select first minimizing differences.
    return min((s[:i]+'-'+s[i:] for i in range(len(ref))),
               key=lambda t:sum(a!=b for a,b in zip(t,ref)))


def consensus(seqs):
    n=Counter(map(len,seqs.values())).most_common(1)[0][0]
    modal={k:s for k,s in seqs.items() if len(s)==n}
    ref=modal[min(modal,key=lambda k:(sum(sum(a!=b for a,b in zip(modal[k],s)) for s in modal.values()),k))]
    aligned={k:project(s,ref) for k,s in seqs.items()}
    core=''.join(Counter(col).most_common(1)[0][0] for col in zip(*aligned.values()))
    if '-' in core:raise ValueError('gap in consensus')
    return aligned,core


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def geometry(btop):
    runs=[]
    for token in re.findall(r'\d+|[^0-9]{2}',btop):
        if token.isdigit():
            if int(token):runs.append((int(token),'='))
        else:
            op='D' if token[0]=='-' else 'I' if token[1]=='-' else 'X'
            if runs and runs[-1][1]==op:runs[-1]=(runs[-1][0]+1,op)
            else:runs.append((1,op))
    return ''.join(str(n)+op for n,op in runs)


def blast(q,genome):
    compressed=genome.suffix=='.gz'
    cmd=['blastn','-query',str(q),'-subject','-' if compressed else str(genome),
         '-task','blastn','-dust','no','-word_size','7','-evalue','0.01',
         '-max_target_seqs','100000','-outfmt',
         '6 sseqid qstart qend sstart send nident length evalue bitscore btop']
    data=None
    if compressed:
        with gzip.open(genome,'rb') as g:data=g.read()
    for line in subprocess.check_output(cmd,input=data).decode().splitlines():
        c,a,b,x,y,m,n,e,score,btop=line.split()
        x,y=int(x),int(y)
        yield [c,int(a)-1,int(b),min(x,y)-1,max(x,y),'+' if x<y else '-',int(m),int(n),e,score,geometry(btop)]


def run(b,out):
    seqs=seeds(b)
    aligned,core=consensus(seqs)
    controls=[]
    for k,t in sorted(aligned.items()):
        _,holdout=consensus({i:s for i,s in seqs.items() if i!=k})
        controls.append([k,len(seqs[k]),t.find('-'),sum(a==b for a,b in zip(t,holdout)),sha(holdout)])
    write(out/'controls.tsv','locus_id size missing matched_heldout heldout_sha256'.split(),controls)
    rows,meta=[],[]
    with TemporaryDirectory(dir=out.parent) as folder:
        q=Path(folder)/'core.fa'
        q.write_text('>core\n'+core+'\n')
        for label,species,path in genomes(b):
            meta.append([label,species,str(path.relative_to(b)),hashlib.sha256(path.read_bytes()).hexdigest()])
            data=list(blast(q,path))
            print(label,len(data),Counter((e[2]-e[1])//50 for e in data),flush=True)
            rows.extend([[label,*e] for e in data])
            write(out/'hsps.tsv.gz',FIELDS,rows)
            write(out/'assemblies.tsv',MD,meta)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

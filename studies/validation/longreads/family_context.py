"""Measure candidate boundaries and possible host or longer-reference origins."""
from family_scan import (defaultdict,Counter,Path,sys,read,write,genomes,rc,sha,
                         fasta_records,TemporaryDirectory,subprocess,assembly,GCF)
from copies_reduce import index,overlap,exons,annotation
from copies_measure import VETO
from copies_seeds import scan,EVIDENCE,reduce
from tevox_ultrashort import fasta

META='id old body_sha size missing wing_N exon annotated context_veto labels tsd expected inverted left_entropy right_entropy'.split()
ALIGN='query subject qstart qend sstart send matches length evalue bitscore'.split()
PAO='Dyak.droYak2.TE_00000499_INT#LTR/Pao'
WIDTH=1000


def contexts(b,src):
    jobs=defaultdict(lambda:defaultdict(list))
    for row in read(src/'candidates.tsv'):jobs[row['assembly']][row['contig']].append(row)
    for name,sp,path in genomes(b):
        if not jobs.get(name):continue
        for c,seq in fasta_records(path):
            for r in jobs[name].pop(c,[]):
                a,z=int(r['start']),int(r['end'])
                x=(b'N'*max(0,WIDTH-a)+seq[max(0,a-WIDTH):z+WIDTH]+b'N'*max(0,z+WIDTH-len(seq))).decode()
                if len(x)!=z-a+2*WIDTH:raise ValueError('incomplete wings')
                if r['strand']=='-':x=rc(x)
                yield r,x[:WIDTH],x[WIDTH:-WIDTH],x[-WIDTH:]
        if jobs[name]:raise ValueError('unmatched targets')
        del jobs[name]
    if jobs:raise ValueError('unknown assemblies')


def hsp(a,b,limit='0.001',word='8'):
    cmd=['blastn','-query',a,'-subject',b,'-task','blastn','-word_size',word,'-dust','no',
         '-evalue',limit,'-max_target_seqs','10000','-outfmt',
         '6 qseqid sseqid qstart qend sstart send nident length evalue bitscore']
    for line in subprocess.check_output(cmd,text=True).splitlines():
        row=line.split()
        if len(row)!=len(ALIGN):raise ValueError('misformatted HSP')
        yield row


def richness(x):
    return len({x[j:j+5] for j in range(len(x)-4) if set(x[j:j+5])<=set('ACGT')})


def run(b,d):
    old=b/'a21/TEvoX-validation'
    history={(r['contig'],int(r['start'])+2,int(r['end'])-2):r['key'] for r in read(old/'outer/sites.tsv')}
    lib=b/'a20/clean'
    seqs=list(contexts(b,d))
    refs=dict(fasta(lib/'library.fa'))
    expected=refs[PAO][674:676]
    if expected!=refs[PAO][888:890]:raise ValueError('wrong Pao reference')
    previous=None
    table=[]
    with TemporaryDirectory(dir=d.parent) as tmp:
        root=Path(tmp)
        q,w,p,t=root/'q.fa',root/'w.fa',root/'p.fa',root/'t'
        p.write_text('>'+PAO+'\n'+refs[PAO]+'\n')
        species={label:sp for label,sp,path in genomes(b)}
        with q.open('w') as body,w.open('w') as wing,t.open('w') as probes:
            for r,l,s,h in seqs:
                name,c,a,z,key=r['assembly'],r['contig'],int(r['start']),int(r['end']),r['id']
                if name!=previous:
                    previous=name
                    genes=index(exons(b,name,species[name]))
                    te=index(annotation(b,name,species[name]))
                old_id=history.get((c,a,z),'.') if name==GCF['yakuba'] else '.'
                tags=sorted({tag for x,y,tag in overlap(te,c,a,z)})
                inv=sum(x==y for x,y in zip(s[:10],rc(s[-10:])))
                repeat=l[-2:]==h[:2] and set(l[-2:])<=set('ACGT')
                table.append([key,old_id,sha(s),len(s),int(bool(set(s)-set('ACGT'))),
                              int(bool(set(l+h)-set('ACGT'))),int(any(overlap(genes,c,a,z))),
                              int(c in genes),int(any(VETO.search(x) for x in tags)),','.join(tags) or '.',
                              int(repeat),int(repeat and l[-2:]==expected),inv,richness(l),richness(h)])
                print('>'+key,s,sep='\n',file=body)
                print('>'+key+'L',l,'>'+key+'R',h,sep='\n',file=wing)
                print(key,s,file=probes)
        write(d/'boundaries.tsv',META,table)
        print('boundaries',len(table),flush=True)
        write(d/'pao.tsv.gz',ALIGN,hsp(w,p))
        # Distant genome-wide searches are conducted separately, prior to this audit.
        write(d/'relatives.tsv.gz',ALIGN,(r for r in hsp(w,w,'1e-8','10')
             if r[0][:-1]<r[1][:-1] and int(r[7])>=60))
        print('wings',flush=True)
        denied=set((lib/'exclude.txt').read_text().splitlines())
        reference={r['reference']:r['family'] for r in read(lib/'references.tsv')}
        write(d/'references.tsv.gz',ALIGN+['family','veto'],([*r,reference[r[1]],int(r[1] in denied)]
              for r in hsp(q,lib/'library.fa')))
        print('references',flush=True)
        left,right=[scan(b,t,b/'a21/copies/scan',sp) for sp in ('yakuba','erecta')]
        null=['.']*5
        write(d/'seed_evidence.tsv.gz',EVIDENCE,
              ([r['id'],len(s),*left.get(r['id'],null),*right.get(r['id'],null)] for r,l,s,h in seqs))
        reduce(d,d,len(seqs))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

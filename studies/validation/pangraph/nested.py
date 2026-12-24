"""Post-selection audit of the two groups mapping into the same long library entry."""
from collections import Counter,defaultdict
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from seed_group import rc
from tevox_ultrashort import fasta
from tevox_relic import write

REF='Dyak.droYak2.TE_00000499_INT#LTR/Pao'
LINK='sample strand size identity matches aligned first end ref_first ref_end start_ext end_ext'.split()
TEST='a b width covered direct inverted distinct'.split()


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def blast(query,subject):
    flags=['blastn','-query',str(query),'-subject',str(subject),'-task','blastn',
           '-dust','no','-word_size','8','-evalue','1e-12',
           '-outfmt','6 qseqid sseqid qstart qend sstart send pident length nident bitscore qseq sseq']
    for line in subprocess.check_output(flags,text=True).splitlines():
        q,r,a,b,c,d,p,n,m,bits,x,y=line.split()
        yield q,r,int(a)-1,int(b),int(c),int(d),p,int(n),int(m),float(bits),x,y


def live(lib,root):
    src=root/'bundle'
    refs=dict(fasta(lib/'library.fa'))
    contexts=dict(fasta(root/'contexts.fa'))
    samples=[k for r in table(src/'groups.tsv') for k in r['members'].split(',')]
    if len(set(samples))!=len(samples):raise ValueError('overlapping samples')
    with TemporaryDirectory() as tmp:
        q,r=Path(tmp)/'all',Path(tmp)/'ref'
        q.write_text(''.join('>'+s+'\n'+contexts[s]+'\n' for s in samples))
        r.write_text('>'+REF+'\n'+refs[REF]+'\n')
        alignments=defaultdict(list)
        for row in blast(q,r):alignments[row[0]].append(row)
        # Compare the long reference to other entries on either side.
        alt=[]
        for _,name,a,b,c,d,p,n,m,bits,x,y in blast(r,lib/'library.fa'):
            if name==REF or n<100 or b<=520 or a>=1050: continue
            alt.append([name,a,b,min(c,d)-1,max(c,d),'+' if c<=d else '-',p,n])
        write(src/'alternatives.tsv','reference first end subject_first subject_end strand identity aligned'.split(),alt)
    links,projected=[],[]
    for k in samples:
        _,_,a,b,c,d,p,n,m,_,x,y=max(alignments[k],key=lambda t:t[9])
        seq=contexts[k]
        z='+' if c<=d else '-'
        if z=='-':
            c,d=d,c
            a,b=len(seq)-b,len(seq)-a
            x,y,seq=rc(x),rc(y),rc(seq)
        links.append([k,z,len(seq)-240,p,m,n,a,b,c-1,d,120-a,b-(len(seq)-120)])
        i,j=a,c-1
        mapping={}
        for u,v in zip(x,y):
            if u!='-' and v!='-':mapping[j]=i
            i+=u!='-'
            j+=v!='-'
        if i!=b or j!=d:raise ValueError('bad alignment')
        projected.append((seq,mapping))
    write(src/'nested.tsv',LINK,links)
    # Conditional search in a fixed +-25 bp grid around the common HSP edges.
    # Paired positions require bases at both ends of the interval.
    data=[]
    for a in range(649,700):
        for b in range(866,917):
            counts=defaultdict(list)
            inversion=usable=0
            for seq,mapping in projected:
                if a not in mapping or b-1 not in mapping:continue
                lo,hi=mapping[a],mapping[b-1]+1
                if lo<10 or hi+10>len(seq):continue
                usable+=1
                inversion+=sum(x==y for x,y in zip(seq[lo:lo+10],rc(seq[hi-10:hi])))>=9
                for w in range(2,11):
                    if seq[lo-w:lo]==seq[hi:hi+w]:
                        counts[w].append(seq[hi:hi+w])
            for w in range(2,11):
                data.append([a,b,w,usable,len(counts[w]),inversion,len(set(counts[w]))])
    write(src/'boundary_grid.tsv',TEST,data)
    score(src,src)


def score(src,d):
    links=table(src/'nested.tsv')
    if [x['sample'] for x in links]!=[k for r in table(src/'groups.tsv') for k in r['members'].split(',')]:
        raise ValueError('wrong member list')
    intervals=[(int(r['ref_first']),int(r['ref_end'])) for r in links]
    left,right=max(x for x,y in intervals),min(y for x,y in intervals)
    if right<=left:raise ValueError('missing common segment')
    outer=[min(int(r['start_ext']),int(r['end_ext'])) for r in links]
    rows=table(src/'boundary_grid.tsv')
    grid=set()
    best=(0,0,0,0,0)
    for r in rows:
        a,b,w,n,m,v,t=(int(r[k]) for k in TEST)
        if ((a,b,w) in grid or not (649<=a<=699 and 866<=b<=916 and 2<=w<=10
               and 0<=t<=m<=n<=len(links) and 0<=v<=n)):
            raise ValueError('invalid boundary measurement')
        grid.add((a,b,w))
        if n>=10 and v>=10:
            best=max(best,(m,w,v,n,t))
    if len(grid)!=51*51*9:raise ValueError('incomplete grid')
    write(d/'nested_summary.tsv',('windows common_first common_end min_extension both10 '
          'duplications width inverted measurable distinct_words').split(),
          [[len(links),left,right,min(outer),sum(x>=10 for x in outer),*best]])
    print((d/'nested_summary.tsv').read_text())


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

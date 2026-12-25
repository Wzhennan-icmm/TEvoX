"""Compare individual extracted intervals. No consensus sequence is generated."""
from extra_live import read,write,collect,dna,search,ALIGN,TemporaryDirectory,Path,sys
from itertools import combinations

BLOCKS={'A':(789615,790227),'B':(796798,797575)}


def edits(x,y):
    # Global Levenshtein, one bit per dynamic-programming row.
    masks={}
    for j,base in enumerate(x):masks[base]=masks.get(base,0)|(1<<j)
    dist=len(x)
    up,down,top=-1,0,1<<(dist-1)
    for base in y:
        eq=masks.get(base,0)
        v=eq|down
        w=(((eq&up)+up)^up)|eq
        plus=down|~(w|up)
        minus=up&w
        if plus&top:dist+=1
        if minus&top:dist-=1
        plus=1|(plus<<1)
        minus<<=1
        up=minus|~(v|plus)
        down=plus&v
    return dist


def measure(b,d):
    pieces,_=collect(b,d)
    c=dna(b/'fly/droYak2.fa','chr3R')
    info=[]
    with TemporaryDirectory(dir=d) as tmp:
        path=Path(tmp)/'intervals'
        with path.open('w') as f:
            for label,(a,u) in BLOCKS.items():
                s=c[a:u].decode()
                pieces[label]=s
                print('>'+label,s,sep='\n',file=f)
                bad=[a+i for i,v in enumerate(s) if v not in 'ACGT']
                info.append([label,a,u,len(bad),min(bad,default='.'),max(bad,default='.')])
        write(d/'intervals.tsv','id first last missing first_missing last_missing'.split(),info)
        for tag,source in [('reference',b/'a20/clean/library.fa'),('internal',path)]:
            hits=[r for r in search(path,source) if int(r[7])>=60]
            write(d/(tag+'.tsv.gz'),ALIGN,hits)
    ids={r['subject'] for tag in ('library','reference') for r in read(d/(tag+'.tsv.gz'))}
    labels=[r for r in read(b/'a20/clean/references.tsv') if r['reference'] in ids]
    curated=[r for r in read(b/'a15/TEvoX-validation/mosaic/curated.tsv') if r['ref'] in ids]
    write(d/'curated.tsv',['ref','name'],([r['ref'],r['name']] for r in curated))
    names='reference family excluded'.split()
    write(d/'labels.tsv',names,([r[k] for k in names] for r in labels))
    rows=[]
    for i,j in combinations(sorted(pieces),2):
        x,y=pieces[i],pieces[j]
        rows.append([i,j,len(x),len(y),edits(x,y),max(len(x),len(y))])
    write(d/'distances.tsv','first second n m edits denominator'.split(),rows)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))

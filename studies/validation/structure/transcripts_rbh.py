"""Assess reciprocal coding support and flag similarity to curated elements."""
from collections import defaultdict
from tempfile import TemporaryDirectory
import subprocess
from pathlib import Path
import sys
import re
from transcripts import ASMS,FIELDS,build,intervals,read,write

LINKS = 'species gene transcript size opponent other_tx other_size strand matches columns offset1 end1 offset2 end2'.split()
CHECK = 'species gene best tx1 tx2 identity coverage1 coverage2 matches runner matches2 distinct'.split()
RBH = 'yakuba erecta yak_tx ere_tx yak_margin ere_margin'.split()
LABELS = 'species gene transcript product reason'.split()
TE = re.compile(r'transpos|retroviral|retrovirus|retroelement|reverse transcriptase|polyprotein|integrase|gag[- /]|\bgag\b|\bpol\b|\bTE\b|gypsy|copia|piggybac|mariner|\bpogo\b|\bR1\b|\bR2\b|helitron|mobile element|virus[- ]like',re.I)


def cds(fly,species):
    records,seq,_=build(fly,species)
    choices={}
    for entry in seq.decode().split('>')[1:]:
        tx,dna=entry.splitlines()
        m=records[tx]
        mask,_=intervals(m)
        if len(dna)!=len(mask):
            raise ValueError('coding mask mismatch')
        coding=''.join(x for x,y in zip(dna,mask) if y)
        old=choices.get(m[2])
        if not old or len(coding)>len(old[1]) or (len(coding)==len(old[1]) and tx<old[0]):
            choices[m[2]]=(tx,coding)
    return choices


def live(root,bundle):
    candidates=defaultdict(set)
    for r in read(bundle/'hits.tsv.gz',FIELDS):
        if int(r[9])>=60:
            candidates[r[4]].add(r[5])
    print('Candidates',[(k,len(s)) for k,s in candidates.items()],flush=True)
    seq={sp:cds(root/'a9/genomes',sp) for sp in ASMS}
    rows=[]
    for sp,other in [('yakuba','erecta'),('erecta','yakuba')]:
        with TemporaryDirectory(dir=bundle.parent) as tmp:
            path=Path(tmp)/'queries.fa'
            path.write_text(''.join('>'+g+'\n'+seq[sp][g][1]+'\n' for g in sorted(candidates[sp])))
            fasta=''.join('>'+g+'\n'+v[1]+'\n' for g,v in sorted(seq[other].items()))
            cmd=['minimap2','-t','1','-x','asm20','-P','-c','-k','13','-w','7','-m','50','-s','60',str(path),'-']
            out=subprocess.check_output(cmd,input=fasta,text=True)
            for line in out.splitlines():
                rival,m,c,d,z,owner,n,a,b,match,span,*_=line.split('\t')
                if int(match)<60:
                    continue
                rows.append([sp,owner,seq[sp][owner][0],n,rival,seq[other][rival][0],m,z,match,span,a,b,c,d])
    write(bundle/'coding.paf.tsv.gz',LINKS,sorted(rows))
    score(bundle,bundle)


def bests(rows):
    # Avoid pooling split or duplicated matches and retain inversion competitors.
    scores=defaultdict(dict)
    for sp,g,tx,n,other,ot,m,z,nt,span,a,b,c,d in rows:
        n,m,nt,span,a,b,c,d=map(int,(n,m,nt,span,a,b,c,d))
        if not (0<=a<b<=n and 0<=c<d<=m and 0<nt<=min(b-a,d-c)<=span):
            raise ValueError('invalid coding alignment')
        score=(nt,nt/span,(b-a)/n,(d-c)/m,z=='+',tx,ot)
        hits=scores[sp,g]
        hits[other]=max(hits.get(other,()),score)
    return scores


def cautions(hits):
    # A curated TE and an annotated transcript may share coding sequence.
    # This should prevent automatic removal, not establish TE provenance.
    labels={}
    risks=defaultdict(set)
    for r in hits:
        sp,g,tx=r[4:7]
        labels[sp,g,tx]=r[-1]
        if TE.search(r[-1]):
            risks[sp,g,tx].add('TE_LIKE')
        n,cds=map(int,r[8:10])
        if (r[0].startswith('FBte') and float(r[7])>=80 and n>=200
                and cds>=120 and 5*cds>=3*n):
            risks[sp,g,tx].add(r[0])
    return [(*k,labels[k],','.join(sorted(v))) for k,v in sorted(risks.items())]


def score(src,out):
    primary=bests(read(src/'coding.paf.tsv.gz',LINKS))
    chosen={}
    rows=[]
    for (sp,g),hits in sorted(primary.items()):
        ordered=sorted(hits.items(),key=lambda x:(-x[1][0],x[0]))
        gene,(n,ident,x,y,sense,tx1,tx2)=ordered[0]
        runner,second=ordered[1] if len(ordered)>1 else ('.',(0,))
        distinct=(sense and n>=120 and min(x,y)>=.7 and ident>=.75 and 10*second[0]<9*n)
        rows.append((sp,g,gene,tx1,tx2,f'{ident:.6f}',f'{x:.6f}',f'{y:.6f}',n,runner,second[0],int(distinct)))
        if distinct:
            chosen[sp,g]=(gene,tx1,n-second[0])
    write(out/'best.tsv',CHECK,rows)
    links=[]
    for (sp,yak),(ere,t,m) in sorted(chosen.items()):
        if sp!='yakuba':
            continue
        q=chosen.get(('erecta',ere))
        if q and q[0]==yak:
            links.append((yak,ere,t,q[1],m,q[2]))
    write(out/'rbh.tsv',RBH,links)
    notes=cautions(read(src/'hits.tsv.gz',FIELDS))
    write(out/'caution.tsv',LABELS,notes)
    print('Dual coding matches',len(links),'Potential TE coding transcripts',len(notes))


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

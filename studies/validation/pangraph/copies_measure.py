"""Whole-query, two-carrier nominations on unmasked fruit fly genomes."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,gzip,hashlib,subprocess,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records
from tevox_relic import VETO
from tevox_ultrashort import fasta

GCA={'yakuba':'GCA_047112585','erecta':'GCA_047116545'}
GCF={'yakuba':'GCF_016746365','erecta':'GCF_003286155'}
U={'yakuba':'droYak2','erecta':'droEre1'}
CARRIERS='locus_id species assembly contig start end strand left body right'.split()
PANEL='locus_id sample assembly contig start end strand role left body right block label host veto saturated'.split()


def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


def opened(path,mode='r'):
    return gzip.open(path,mode+'t',newline='') if path.suffix=='.gz' else path.open(mode,newline='')


def write(path,fields,rows):
    with opened(path,'w') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def read(path):
    with opened(path) as h:
        yield from csv.DictReader(h,delimiter='\t')


def assembly(base,t):
    if t in {'dm6',*U.values()}:
        return base/'fly'/(t+'.fa')
    return next((base/'a9/genomes').glob(t+'*.fa'))


def physical(path,calls):
    jobs=defaultdict(list)
    for x in calls:
        jobs[x[0]].append(x)
    for c,seq in fasta_records(path):
        if c not in jobs:
            continue
        for _,a,b,z,tag in jobs.pop(c):
            if a<120 or b+120>len(seq) or a>=b:
                raise ValueError(f'out of range {tag}')
            text=seq[a-120:b+120].decode().upper()
            if z=='-':
                text=rc(text)
            yield c,a,b,z,tag,text[:120],text[120:-120],text[-120:]
    if jobs:
        raise ValueError('unmatched contigs')


def collect(base,out):
    carriers=[]
    multi=[]
    for genome,t in GCA.items():
        spans=[]
        for panel in ('a17/genome','a17/genome/rescue'):
            for r in read(base/panel/'coords.tsv'):
                if r['sample']==genome:
                    spans.append((r['contig'],int(r['start']),int(r['end']),r['strand'],r['locus_id']))
        for r in read(base/'a19/copies/bundle/coding/source.tsv'):
            if r['species']==genome:
                spans.append((r['contig'],int(r['start']),int(r['end']),r['strand'],r['locus_id']))
        for c,a,b,z,k,l,s,r in physical(assembly(base,t),spans):
            carriers.append([k,genome,t,c,a,b,z,l,s,r])
    for genome,t in U.items():
        old={r['locus_id']:r for r in read(base/'a16/ultra/raw/alleles.tsv') if r['sample']==t}
        with (out/'u.txt').open('w') as f:
            for k,h in sorted(old.items()):
                print(k,h['left']+h['body']+h['right'],file=f)
        members={}
        data=subprocess.check_output([out/'scan',out/'u.txt',assembly(base,t),'exact'],text=True)
        for line in data.splitlines():
            x,k,*parts=line.split()
            if x=='H':
                c,a,b,z,m=parts
                a,b=int(a),int(b)
                h=old[k]
                l,r=len(h['left']),len(h['right'])
                a,b=(a+l,b-r) if z=='+' else (a+r,b-l)
                members.setdefault(k,[]).append([k,genome,t,c,a,b,z,h['left'],h['body'],h['right']])
        if len(members)!=len(old):
            raise ValueError('unmatched U '+str((set(old)-set(members),len(members),[k for k,v in members.items() if len(v)>1])))
        multi.extend((k,t,len(v)) for k,v in members.items() if len(v)>1)
        carriers.extend(x[0] for x in members.values())
    write(out/'ambiguous.tsv','locus_id assembly hits'.split(),multi)
    spans=[]
    bed=[line.split() for line in (base/'fly/dm6.bed').read_text().splitlines()]
    for fam,i in [('POGON1',1),('Transib-N1_DM',2)]:
        hits=[(c,int(a),int(b),z) for c,a,b,_,_,z,label,_ in bed if label==fam]
        if i==1:
            hits=[h for h in hits if h[2]-h[1]==186]
        else:
            hits.sort(key=lambda h:h[1]-h[2])
        for j in range(2):
            spans.append((*hits[j],('K%06d'%i,'control'+str(j+1))))
    for c,a,b,z,(k,t),l,s,r in physical(assembly(base,'dm6'),spans):
        carriers.append([k,t,'dm6',c,a,b,z,l,s,r])
    grouped=defaultdict(list)
    for k,sp,t,c,a,b,z,l,s,r in carriers:
        grouped[k].append(s)
    print('paired',Counter(k[0] for k in grouped),'min/max lengths',min(len(h) for v in grouped.values() for h in v),max(len(h) for v in grouped.values() for h in v),flush=True)
    if any(len(v)!=2 for v in grouped.values()):
        raise ValueError('unpaired body')
    write(out/'carriers.tsv.gz',CARRIERS,carriers)
    with (out/'probe.txt').open('w') as f:
        for k,bodies in sorted(grouped.items()):
            for body in bodies:
                print(k,body,file=f)


def search(base,out):
    for t in [*GCA.values(),*GCF.values(),'dm6']:
        fn=assembly(base,t)
        mode='scan'
        data=subprocess.check_output([out/'scan',out/'probe.txt',fn,mode],text=True)
        with gzip.open(out/(t+'.hits.gz'),'wt') as h:
            h.write(data)
        print(t,data.count('H\t'),flush=True)



def screens(base,out):
    from tevox_transcripts import build_transcripts
    blocked=set((base/'a20/clean/exclude.txt').read_text().splitlines())
    for name,match in [('veto',False),('decoy',True)]:
        data=''.join('>'+k+'\n'+s+'\n' for k,s in fasta(base/'a20/clean/library.fa')
                     if k in blocked and k.startswith('TEvoX_host_')==match)
        call_screener(out,name,data.encode())
    for genome,t in GCF.items():
        gff=next((base/'a9/genomes').glob(t+'*.gff.gz'))
        _,data,_=build_transcripts(genome,assembly(base,t),gff)
        call_screener(out,genome,data)


def call_screener(out,name,data):
    dump=subprocess.check_output([out/'scan',out/'probe.txt','/dev/stdin','library'],input=data)
    with gzip.open(out/(name+'.hits.gz'),'wb') as dest:
        dest.write(dump)
    print(name,dump.count(b'H\t'),flush=True)


if __name__=='__main__':
    base,out=map(Path,sys.argv[2:])
    out.mkdir(exist_ok=True)
    if sys.argv[1]=='prepare':
        collect(base,out)
    elif sys.argv[1]=='screen':
        screens(base,out)
    elif sys.argv[1]=='scan':
        search(base,out)
    else:
        raise ValueError('unknown operation')

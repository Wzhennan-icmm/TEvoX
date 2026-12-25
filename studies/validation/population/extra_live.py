"""Diagnostic only. Compare one raw insertion per spot with the nearby duplicated arms."""
from pao_live import read,write,Path,sys,genomes,fasta_records,Y,subprocess,rc,FIELDS
from family_context import ALIGN
from tempfile import TemporaryDirectory
from hashlib import sha256
import re,gzip,csv

CENTER=2949155
ORIGIN=779000


def dna(p,c):
    return next(s for k,s in fasta_records(p) if k==c)


def search(q,subject):
    cmd=['blastn','-query',q,'-subject',subject,'-task','blastn','-word_size','8','-dust','no',
         '-evalue','1e-8','-max_target_seqs','10000','-outfmt',
         '6 qseqid sseqid qstart qend sstart send nident length evalue bitscore']
    for line in subprocess.check_output(cmd,text=True).splitlines():
        yield line.split()


def fragment(r):
    t=int(r['tstart'])
    q=int(r['qstart']) if r['strand']=='+' else int(r['length'])-int(r['qend'])
    found=[]
    for m,op in re.findall('([0-9]+)([ID=X])',r['cigar']):
        n=int(m)
        if n>=500 and op=='I' and abs(t-CENTER)<=20:found.append((q,q+n,t))
        if op!='I':t+=n
        if op!='D':q+=n
    if len(found)!=1:raise ValueError('ambiguous gap')
    return found[0]


def collect(b,d):
    csv.field_size_limit(1<<22)
    batch=d.parent/'batch'
    obs=[r for r in read(batch/'observations.tsv') if r['id']=='F0019' and r['sample']=='SAMN20511701']
    keys={(r['query'],r['start'],r['end'],r['strand']) for r in obs}
    observed={r['query'] for r in obs}
    gaps=[]
    records={}
    raw={}
    for path in sorted(batch.glob('SRR*/map.tsv.gz')):
        for r in read(path):
            k=path.parent.name+'.'+r['query']
            key=(k,r['tstart'],r['tend'],r['strand'])
            if key not in keys:continue
            keys.remove(key)
            a,u,t=fragment(r)
            with gzip.open(d.parent/'extra-input'/(k+'.gz'),'rt') as f:s=f.read().strip().upper()
            if len(s)!=int(r['length']):raise ValueError('read length')
            raw[k]=s
            x=(s if r['strand']=='+' else rc(s))[a:u]
            if len(x)!=u-a:raise ValueError('gap')
            gaps.append([k,r['strand'],r['tstart'],r['tend'],a,u,t,u-a,sha256(x.encode()).hexdigest()])
            rank=(int(r['matches']),int(r['mapq']),int(r['span']))
            if k not in records or rank>records[k][0]:records[k]=(rank,x,t)
    if keys or set(records)!=observed:raise ValueError('incomplete scan')
    write(d/'pass.tsv','query strand start end qlo qhi cut size sha256'.split(),gaps)
    pieces={}
    meta=[]
    for i,k in enumerate(sorted(records),1):
        rank,x,t=records[k]
        tag=f'R{i:02d}'
        pieces[tag]=x
        meta.append([tag,k,len(x),t,sha256(raw[k].encode()).hexdigest(),sha256(x.encode()).hexdigest()])
    write(d/'spots.tsv','id query size cut raw_sha256 fragment_sha256'.split(),meta)
    return pieces,raw


def live(b,d):
    p={t:g for t,_,g in genomes(b)}
    pieces,raw=collect(b,d)
    ref=dna(p[Y],'NC_052530.2')
    yak=dna(p['droYak2'],'chr3R')
    with TemporaryDirectory(dir=d) as tmp:
        q=Path(tmp)/'q'
        subject=Path(tmp)/'s'
        with q.open('w') as f:
            for side,a,u in [('L',-1200,0),('R',0,1200),('lb',-5200,-1200),('rb',1200,5200)]:
                print('>'+side,ref[CENTER+a:CENTER+u].decode(),sep='\n',file=f)
        subject.write_text('>chr3R\n'+yak[ORIGIN:809000].decode()+'\n')
        rows=[r for r in search(q,subject) if int(r[7])>=200]
        write(d/'dro_hits.tsv',ALIGN,rows)
        for k in rows:print(k[0],k[2],k[3],int(k[4])+ORIGIN-1,int(k[5])+ORIGIN,k[6],k[7],flush=True)
        with q.open('w') as f:
            for k,x in pieces.items():print('>'+k,x,sep='\n',file=f)
        for option,target in [('pair',q),('local',subject),('library',b/'a20/clean/library.fa')]:
            rows=[r for r in search(q,target) if int(r[7])>=60]
            write(d/(option+'.tsv.gz'),ALIGN,rows)
            print(option,len(rows),rows[:2],flush=True)
        data=''.join('>'+k+'\n'+x+'\n' for k,x in raw.items())
        cmd=['minimap2','-x','map-pb','-t','2','-c','--eqx','-N','20','-p','0.3',p['droYak2'],'-']
        align=[]
        for line in subprocess.check_output(cmd,input=data,text=True,stderr=subprocess.DEVNULL).splitlines():
            vals=line.split('\t')
            if int(vals[10])<800:continue
            tags={k[:2]:k[5:] for k in vals[12:]}
            align.append([*vals[:12],tags['cg'],tags['tp']])
        write(d/'maps.tsv.gz',FIELDS+['type'],align)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))

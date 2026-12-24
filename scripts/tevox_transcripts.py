"""TEvoX: align spliced Gnomon mRNAs to the raw TE library.

All alignment measurements are zero-based half-open. Never infer host
origin from a transcript hit alone.
"""
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote
import csv
import gzip
import hashlib
import re
import subprocess

CMD = ['minimap2','-t','1','-x','asm20','-c','--eqx','-k','11','-w','5','-m','30',
       '-n','3','-N','100','-p','0.5','-s','40','--secondary=yes']
FIELDS = 'reference start end strand species gene transcript identity aligned cds exons junctions product'.split()
RAW = 'reference start end strand species transcript qstart qend cigar'.split()
MODELS = 'species transcript gene contig direction exons coding product'.split()
CHECK = 'reference start end strand species gene transcript qstart qend match span exon_pairs crossed'.split()


def write(path,header,rows):
    with (gzip.open(path,'wt') if path.suffix=='.gz' else path.open('w')) as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def read(path,header):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        r=csv.reader(f,delimiter='\t')
        if next(r,None)!=header:
            raise ValueError('bad header')
        for row in r:
            if len(row)!=len(header):
                raise ValueError('bad record')
            yield row


def span(rows):
    return ','.join(f'{a}-{b}' for a,b in rows) or '.'


def parse(text):
    return [] if text=='.' else [tuple(map(int,x.split('-'))) for x in text.split(',')]


def annotation(f):
    models={}
    entries=defaultdict(list)
    with (gzip.open(f,'rt') if f.suffix=='.gz' else f.open()) as fh:
        for line in fh:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            c,_,kind,a,b,score,z,frame,attr=line.rstrip().split('\t')
            if kind not in ('mRNA','exon','CDS'):
                continue
            d={k:unquote(v) for k,v in (x.split('=',1) for x in attr.split(';') if '=' in x)}
            if kind=='mRNA':
                if 'ID' not in d or d['ID'] in models:
                    raise ValueError('missing or duplicate GFF3 mRNA ID')
                models[d['ID']]=(d.get('transcript_id',d['ID']),d.get('gene',d.get('Parent',d['ID'])),c,z)
            elif 'Parent' in d:
                for name in d['Parent'].split(','):
                    entries[name].append((c,z,kind,int(a)-1,int(b),d.get('product','.')))
    return models,entries


def build_transcripts(species,assembly,annotation_path):
    from tevox_locate import fasta_records
    header,features=annotation(annotation_path)
    genome=dict(fasta_records(assembly))
    models={}
    queries=bytearray()
    counts=Counter(mRNAs=len(header))
    for key,(tx,gene,c,z) in sorted(header.items()):
        rows=features[key]
        if (z not in ('+','-') or any(x[0]!=c or x[1]!=z for x in rows)
                or any(x in tx for x in ' \t')):
            counts['invalid']+=1
            continue
        exons=sorted((x[3],x[4]) for x in rows if x[2]=='exon')
        coding=[(x[3],x[4]) for x in rows if x[2]=='CDS']
        if not exons or not coding or any(y[0]<x[1] for x,y in zip(exons,exons[1:])):
            counts['invalid']+=1
            continue
        if c not in genome or any(not 0<=a<b<=len(genome[c]) for a,b in exons+coding):
            raise ValueError('transcript outside assembly at '+tx)
        if z=='-':
            exons.reverse()
        seq=''.join(genome[c][a:b].decode() if z=='+' else
                    genome[c][a:b].decode().translate(str.maketrans('ACGTRYKMSWBDHVN','TGCAYRMKSWVHDBN'))[::-1]
                    for a,b in exons)
        if tx in models:
            raise ValueError('duplicate transcript')
        product=next(x[5] for x in rows if x[2]=='CDS')
        models[tx]=(species,tx,gene,c,z,span(exons),span(coding),product)
        queries.extend(('>'+tx+'\n'+seq+'\n').encode())
        counts['nt']+=len(seq)
    counts['used']=len(models)
    return models,queries,counts


def file_digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def measure(library,hosts,bundle,root=None):
    bundle.mkdir(parents=True,exist_ok=True)
    models,alignments,stats=[],[],[]
    inputs=[library]
    for species,assembly,gff in hosts:
        inputs.extend((assembly,gff))
        tx,seq,counts=build_transcripts(species,assembly,gff)
        if not tx:
            raise ValueError('no usable mRNA models in '+str(gff))
        seen=set()
        print(species,counts,flush=True)
        data=subprocess.check_output([*CMD,library,'-'],input=seq)
        del seq
        for line in data.decode().splitlines():
            query,n,a,b,z,ref,m,x,y,num,size,mq,*tags=line.split('\t')
            counts['paf']+=1
            if int(size)<60:
                continue
            cigar=next(t[5:] for t in tags if t.startswith('cg:Z:'))
            seen.add(query)
            alignments.append((ref,x,y,z,species,query,a,b,cigar))
        models.extend(tx[k] for k in sorted(seen))
        counts['aligned']=len(seen)
        stats.append([species,*[counts[k] for k in 'mRNAs invalid used nt paf aligned'.split()]])
        print(species,counts,flush=True)
    write(bundle/'models.tsv.gz',MODELS,models)
    write(bundle/'alignments.tsv.gz',RAW,alignments)
    write(bundle/'source.tsv','path sha256'.split(),[(p.relative_to(root) if root else p,file_digest(p)) for p in inputs])
    write(bundle/'counts.tsv','species mRNAs invalid used nt paf aligned'.split(),stats)
    score(bundle,bundle)


def intervals(model):
    species,tx,gene,c,z,exons,cds,prod=model
    coords=parse(exons)
    offset=0
    coding=bytearray()
    breaks=[]
    for a,b in coords:
        if b<=a:
            raise ValueError('bad exon')
        mask=bytearray(b-a)
        for x,y in parse(cds):
            i,j=max(x,a),min(y,b)
            if i<j:
                mask[i-a:j-a]=b'\x01'*(j-i)
        coding.extend(mask if z=='+' else mask[::-1])
        offset+=b-a
        breaks.append(offset)
    return coding,breaks


def pieces(row):
    ref,x,y,z,species,tx,a,b,cigar=row
    x,y,a,b=map(int,(x,y,a,b))
    query=a if z=='+' else b
    step=1 if z=='+' else -1
    pos=x
    runs=[]
    tokens=re.findall(r'([1-9]\d*)([=XID])',cigar)
    if (not tokens or ''.join(n+t for n,t in tokens)!=cigar or z not in ('+','-')
            or not (0<=x<y and 0<=a<b)):
        raise ValueError('invalid extended CIGAR')
    for n,t in tokens:
        n=int(n)
        if t in '=X':
            # Each position records its query and TE coordinates.
            start=query if step==1 else query-1
            runs.extend((start+step*i,pos+i,int(t=='=')) for i in range(n))
        elif n>=12 and runs:
            yield runs
            runs=[]
        if t!='D':
            query+=step*n
        if t!='I':
            pos+=n
    if pos!=y or query!=(b if z=='+' else a):
        raise ValueError('alignment span mismatch')
    if runs:
        yield runs


def annotate(row,model):
    coding,breaks=intervals(model)
    coords=parse(model[5])
    ref,_,_,z,species,tx,qa,qb,_=row
    if not 0<=int(qa)<int(qb)<=len(coding):
        raise ValueError('alignment outside transcript')
    for runs in pieces(row):
        n=len(runs)
        if n<60:
            continue
        x,y=runs[0][1],runs[-1][1]+1
        a,b=sorted((runs[0][0],runs[-1][0]))
        b+=1
        total=b-a+y-x-n
        same=sum(r[2] for r in runs)
        if same*10<7*total:
            continue
        hits={i:(p,m) for i,p,m in runs}
        paired=[]
        crossed=[]
        before=0
        for j,end in enumerate(breaks):
            paired.append(sum(i in hits for i in range(max(a,before),min(end,b))))
            before=end
            if j+1==len(breaks):
                continue
            # Tiny gaps in Gnomon features can reflect frameshift corrections.
            x0,x1=coords[j]
            y0,y1=coords[j+1]
            if max(y0-x1,x0-y1)<20:
                continue
            if end-12<(breaks[j-1] if j else 0) or end+12>breaks[j+1]:
                continue
            arm=[hits.get(i) for i in range(end-12,end+12)]
            if None in arm or abs(arm[0][0]-arm[-1][0])!=23:
                continue
            if min(sum(x[1] for x in g) for g in (arm[:12],arm[12:]))>=10:
                crossed.append(end)
        info=[ref,x,y,z,species,model[2],tx]
        cov=sum(coding[i] for i in hits)
        feature=[*info,f'{100*same/total:.5f}',n,cov,sum(i>=12 for i in paired),len(crossed),model[-1]]
        audit=[*info,a,b,same,total,','.join(map(str,paired)),','.join(map(str,crossed)) or '.']
        yield feature,audit


def score(src,out):
    out.mkdir(parents=True,exist_ok=True)
    genes=defaultdict(list)
    models={(r[0],r[1]):r for r in read(src/'models.tsv.gz',MODELS)}
    for row in read(src/'alignments.tsv.gz',RAW):
        for hit,audit in annotate(row,models[row[4],row[5]]):
            genes[hit[0],hit[4],hit[5],hit[3]].append((hit,audit))
    selected=[]
    for _,group in sorted(genes.items()):
        keep=[]
        def rank(item):
            hit,aux=item
            return (-int(hit[11]>0),-hit[11],-hit[9],-hit[8],-aux[9],hit[6],hit[1])
        for hit,audit in sorted(group,key=rank):
            a,b=hit[1:3]
            if any(5*(min(y,b)-max(x,a))>=4*min(y-x,b-a) for x,y in keep):
                continue
            keep.append((a,b))
            selected.append((hit,audit))
    selected.sort()
    write(out/'hits.tsv.gz',FIELDS,(h for h,a in selected))
    write(out/'audit.tsv.gz',CHECK,(a for h,a in selected))
    print('retained',len(selected),'of',sum(map(len,genes.values())),flush=True)

"""Check the long truncation controls for overlap with host coding sequence."""
from collections import defaultdict
from pathlib import Path
import gzip,re,subprocess,sys
from copies import table, write, opened

TARGETS={'yakuba':'GCF_016746365.2','erecta':'GCF_003286155.1'}
RANGES='locus_id species assembly contig strand start end core_start core_end'.split()
FEATURES='species assembly contig strand start end phase transcript gene protein product all_introns_samples coverage'.split()


def sources(base):
    root=base/'a13/renew'
    rows=list(table(root/'both.tsv'))
    lookup={r['locus_id']:r for r in table(root/'other.tsv')}
    for record in table(base/'a16/trim/labels.tsv'):
        k=record['locus_id']
        r=rows[int(k[1:])-1]
        if any(lookup[k][f]!=r[f] for f in ['x','y']) or lookup[k]['contig']!=r['other']:
            raise ValueError('wrong interval numbering')
        n=int(record['length'])
        for g in TARGETS:
            c,a,b=(r[x] for x in (('contig','start','end') if g==r['species'] else ('other','x','y')))
            a,b=int(a),int(b)
            z='+' if g=='yakuba' else r['sense']
            q=(b-a-n)//2
            x=a+q if z=='+' else b-q-n
            yield k,g,'GCA',c,z,a,b,x,x+n


def map_query(rows,g,base,out):
    ids={k+'.'+s for k,s,*_ in rows if g==s}
    with (base/'a13/renew/full.fa').open() as f:
        inputs={h[1:].strip():next(f).strip() for h in f}
    query=''.join('>'+k+'\n'+inputs[k]+'\n' for k in sorted(ids))
    path=next((base/'a9/genomes').glob(TARGETS[g]+'*.fa'))
    cmd=['minimap2','-t','1','-c','--eqx','-x','asm5',str(path),'-']
    result=subprocess.check_output(cmd,input=query,text=True)
    with opened(out/(g+'.paf.gz'),'w') as f:
        f.write(result)


def project(seq,n):
    fields=seq.split()
    full,qstart,qend,z=int(fields[1]),int(fields[2]),int(fields[3]),fields[4]
    q,t=(qstart if z=='+' else full-qend),int(fields[7])
    cigar=next(f[5:] for f in fields if f.startswith('cg:Z:'))
    mapped={}
    for width,op in re.findall(r'(\d+)([=XID])',cigar):
        w=int(width)
        if op in '=X':
            for j in range(w):
                i=q+j if z=='+' else full-1-q-j
                mapped[i]=(t+j,op=='=')
        if op!='D':
            q+=w
        if op!='I':
            t+=w
    if t!=int(fields[8]) or q!=(qend if z=='+' else full-qstart):
        raise ValueError('unrecognized CIGAR')
    a,b=1000,full-1000
    x=(full-n)//2
    boundary=(a,b-1,x,x+n-1)
    if any(i not in mapped for i in boundary):
        return
    p,r,u,v=(mapped[i][0] for i in boundary)
    score=sum(i in mapped and mapped[i][1] for i in range(a,b))
    core=sum(i in mapped and mapped[i][1] for i in range(x,x+n))
    return [fields[5],z,min(p,r),max(p,r)+1,min(u,v),max(u,v)+1,score,core,int(fields[11])]


def lift(rows,src):
    lengths={(k,g):y-x for k,g,_,_,_,a,b,x,y in rows}
    output=[]
    for g in TARGETS:
        with opened(src/(g+'.paf.gz'),'r') as f:
            selected=defaultdict(list)
            for line in f:
                k=line.split()[0].split('.')[0]
                if int(line.split()[11])<40 or 'tp:A:P' not in line:
                    continue
                h=project(line,lengths[k,g])
                if h:
                    selected[k].append(h)
            for k,v in sorted(selected.items()):
                if len(v)==1:
                    output.append([k,g,'GCF',*v[0]])
    return output


def inspect(base,rows,assembly,g):
    if assembly=='GCA':
        labels={r['element']:r['contig'] for r in table(base/'a13/renew/chromosomes.tsv') if r['species']==g}
        path=base/('a9/library/30_fly_genomes/Annotations/Gene_annotation/D.'+g+'.hic_scaffolds_final.gff.gz')
    else:
        labels={}
        path=next((base/'a9/genomes').glob(TARGETS[g]+'*gff.gz'))
    bounds=defaultdict(list)
    for _,species,t,c,_,a,b,*_ in rows:
        if t==assembly and species==g:
            bounds[c].append((a,b))
    products={}
    segments=[]
    overlap=set()
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields=line.rstrip().split('\t')
            if len(fields)!=9:
                continue
            c,_,kind,x,y,_,z,phase,attrs=fields
            c=labels.get(c,c)
            if kind not in ('CDS','mRNA') or c not in bounds:
                continue
            data=dict(q.split('=',1) for q in attrs.split(';') if '=' in q)
            if kind=='mRNA':
                evidence=data.get('model_evidence','')
                count=re.search(r'(\d+) samples? with support for all annotated introns',evidence)
                coverage=re.search(r'(\d+)%25 coverage',evidence)
                products[data['ID']]=[data.get('gene',data['Parent']),count[1] if count else '.',coverage[1] if coverage else '.']
                continue
            i,j=int(x)-1,int(y)
            tx=data['Parent']
            segments.append([g,assembly,c,z,i,j,phase,tx,data.get('protein_id','.'),data.get('product','.')])
            if any(i<b and j>a for a,b in bounds[c]):
                overlap.add(tx)
    for s in segments:
        if s[7] in overlap:
            gene,n,p=products.get(s[7],['.','.','.'])
            yield [*s[:8],gene,*s[8:],n,p]


def measure(base,out):
    out.mkdir()
    rows=list(sources(base))
    write(out/'source.tsv',RANGES,rows)
    for g in TARGETS:
        map_query(rows,g,base,out)
    refs=lift(rows,out)
    features=[]
    for g in TARGETS:
        for a in ('GCA','GCF'):
            features.extend(inspect(base,rows+refs,a,g))
    write(out/'segments.tsv',FEATURES,sorted(features))


if __name__=='__main__' and sys.argv[1]=='measure':
    measure(*map(Path,sys.argv[2:]))


def coding(src,out):
    rows=[[*(r[x] for x in RANGES[:5]),*(int(r[x]) for x in RANGES[5:])] for r in table(src/'source.tsv')]
    refs=lift(rows,src)
    write(out/'lift.tsv',RANGES+['body_matches','core_matches','mapq'],refs)
    tx=defaultdict(list)
    for r in table(src/'segments.tsv'):
        tx[r['species'],r['assembly'],r['contig'],r['transcript']].append(r)
    result=[]
    for k,g,t,c,z,a,b,x,y,*_ in rows+refs:
        for (species,assembly,ctg,transcript),parts in sorted(tx.items()):
            if (g,t,c)!=(species,assembly,ctg):
                continue
            r=parts[0]
            strand=r['strand']
            ranges=sorted([(int(i['start']),int(i['end'])) for i in parts],reverse=(strand=='-'))
            body=sum(max(0,min(b,j)-max(a,i)) for i,j in ranges)
            core=sum(max(0,min(y,j)-max(x,i)) for i,j in ranges)
            offset=0
            start=end=distance='.'
            for pos,(i,j) in enumerate(ranges):
                if i<=x<y<=j:
                    start=offset+(x-i if strand=='+' else j-y)
                    end=start+y-x
                    if pos+1<len(ranges):
                        distance=(j-y if strand=='+' else x-i)
                offset+=j-i
            if body:
                result.append([k,g,t,c,z,a,b,x,y,transcript,r['gene'],r['protein'],r['product'],
                               strand,body,core,start,end,distance,r['all_introns_samples'],r['coverage']])
    write(out/'coding.tsv',RANGES+('transcript gene protein product coding_strand body_cds_bp '
                                    'core_cds_bp spliced_start spliced_end to_donor all_introns_samples coverage').split(),result)


if __name__=='__main__' and sys.argv[1]=='score':
    coding(*map(Path,sys.argv[2:]))

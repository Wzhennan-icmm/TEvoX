"""Assign conflict evidence and merge redundant genomic nominations."""
from collections import defaultdict,Counter
from bisect import bisect_left
from itertools import accumulate
from pathlib import Path
import gzip,sys
from copies_measure import GCA,GCF,U,PANEL,read,write,assembly,physical,VETO

OBS='locus_id sample assembly contig start end strand role match left_words right_words label exon covered direct_veto extension'.split()
ALERT='locus_id prior_host prior_veto splice annotation_exon masked veto_reference decoy yakuba ere cDNA_yak cDNA_ere overflow ambiguous'.split()
TAGS='locus_id block role count assemblies host veto saturated'.split()
BYGENOME='locus_id assembly n'.split()
EDGES='locus_id sample1 sample2 reason'.split()
SUMMARY='locus_id raw copies blocks independent unflagged host veto saturated'.split()


def parse_hits(out,name):
    with gzip.open(out/(name+'.hits.gz'),'rt') as f:
        for line in f:
            mode,k,*v=line.split()
            yield mode,k,v


def warnings(base,out,keys):
    ledger={r['locus_id']:r for r in read(base/'a20/TEvoX-validation/ledger.tsv')}
    screen={r['locus_id']:r for r in read(base/'a20/TEvoX-validation/loci.tsv') if r['panel']!='strict'}
    splice={r['locus_id']:r for r in read(base/'a16/panel.tsv')}
    multi={r['locus_id'] for r in read(out/'ambiguous.tsv')}
    names=['veto','decoy','yakuba','erecta']
    hits={t:{k:v for x,k,v in parse_hits(out,t) if x=='H'} for t in names}
    sat=defaultdict(set)
    counts=[]
    for t in [*GCA.values(),*GCF.values(),'dm6']:
        for x,k,v in parse_hits(out,t):
            if x=='X':
                counts.append([k,t,v[0]])
                if int(v[0])>32:
                    sat[k].add(t)
    write(out/'bundle/counts.tsv.gz',BYGENOME,counts)
    for k in sorted(keys):
        old=screen.get(k,{})
        status=ledger.get(k,{})
        earlier=splice.get(k,{})
        sp=(earlier.get('splice','UNASSESSED')!='UNASSESSED' or status.get('splice_alert')=='1')
        exon=any(status.get(g+'_context')=='EXON' for g in GCA)
        masked=(old.get('overlap_bp','0')!='0' or old.get('new_overlap_bp','0')!='0'
                or old.get('family_review') in ('CDS_CONFLICT','HOST_COMPETITOR','HOST_OVERLAP'))
        veto=(old.get('veto','.')!='.' or earlier.get('history_veto')=='1' or
              any(old.get(c) in ('EXCLUDED','EXCLUDED_COMPETITOR') for c in ('original_class','clean_class')))
        yield [k,int(old.get('prior_CDS')=='1'),int(veto),int(sp),int(exon),int(masked),
               *(hits[n].get(k,['.'])[0] for n in names),
               *(hits[n].get(k,['.'])[-1] for n in names[2:]),
               ','.join(sorted(sat[k])) or '.',int(k in multi)]


def index(rows):
    bed=defaultdict(list)
    for c,a,b,v in rows:
        bed[c].append((a,b,v))
    for c,items in bed.items():
        items.sort()
        bed[c]=([a for a,b,v in items],list(accumulate((b for a,b,v in items),max)),items)
    return bed


def overlap(bed,c,a,b):
    if c in bed:
        starts,ends,items=bed[c]
        i=bisect_left(starts,b)-1
        while i>=0 and ends[i]>a:
            x,y,v=items[i]
            if y>a:
                yield x,y,v
            i-=1


def annotation(base,t,sp):
    if t in GCA.values():
        for line in (base/'a13/renew/te.bed').read_text().splitlines():
            genome,c,a,b,v=line.split()
            if genome==sp:
                yield c,int(a),int(b),v
    elif t in {'dm6',*U.values()}:
        with (base/'fly'/(t+'.bed')).open() as h:
            for line in h:
                c,a,b,_,_,_,v,kind=line.split()
                yield c,int(a),int(b),v+'#'+kind
    elif t==GCF['erecta']:
        with gzip.open(next((base/'a9/genomes').glob(t+'*rm.out.gz')),'rt') as h:
            for line in h:
                fields=line.split()
                if not fields or not fields[0].isdigit():
                    continue
                c,a,b=fields[4:7]
                v,kind=fields[9:11]
                if kind not in ('Simple_repeat','Low_complexity'):
                    yield c,int(a)-1,int(b),v+'#'+kind


def exons(base,t,sp):
    if t=='dm6':
        with gzip.open(base/'a15/genomes/dm6.ncbiRefSeq.txt.gz','rt') as h:
            for line in h:
                fields=line.split('\t')
                for a,b in zip(fields[9].strip(',').split(','),fields[10].strip(',').split(',')):
                    yield fields[2],int(a),int(b),'exon'
        return
    if t in GCA.values():
        labels={r['element']:r['contig'] for r in read(base/'a13/renew/chromosomes.tsv') if r['species']==sp}
        gff=base/('a9/library/30_fly_genomes/Annotations/Gene_annotation/D.'+sp+'.hic_scaffolds_final.gff.gz')
    elif t in GCF.values():
        labels=None
        gff=next((base/'a9/genomes').glob(t+'*gff.gz'))
    else:
        return
    with gzip.open(gff,'rt') as h:
        for line in h:
            if line.startswith('#'):
                continue
            v=line.split('\t',5)
            if len(v)<6 or v[2] not in ('exon','CDS'):
                continue
            c=v[0] if labels is None else labels.get(v[0])
            if c:
                yield c,int(v[3])-1,int(v[4]),v[2]


def words(s):
    return {w for j in range(len(s)-14) for w in [s[j:j+15]]
            if set(w)<=set('ACGT') and len(set(w))>=3 and max(map(w.count,'ACGT'))<10}


def metadata(t,c,a,b,te,genes):
    overlaps=list(overlap(te,c,a,b))
    flags={z for x,y,z in overlaps}
    labels={z for x,y,z in overlaps if 5*(min(y,b)-max(x,a))>=4*max(y-x,b-a)}
    tag=next(iter(labels)) if len(labels)==1 and labels==flags else 'PARTIAL' if flags else '.'
    exon=int(any(overlap(genes,c,a,b)))
    return tag,exon,int(c in genes),int(any(VETO.search(k) for k in flags))


def graph(records):
    prev={}
    left,right=defaultdict(set),defaultdict(set)
    for k,u,t,c,a,b,_,role,_,l,r in sorted(records,key=lambda x:(x[2],x[3],x[4],x[1])):
        if (t,c) in prev:
            v,hi=prev[t,c]
            if a-hi<50000:
                yield k,v,u,'near'
            prev[t,c]=u,max(b,hi)
        else:
            prev[t,c]=u,b
        def register(index,tokens):
            found=set()
            for word in tokens:
                found.update(index[word])
                index[word].add(u)
            return found
        both=register(left,l)&register(right,r)
        for v in sorted(both):
            yield k,v,u,'both'
    ca=[h[1] for h in records if h[7]=='carrier']
    if len(ca)!=2:
        raise ValueError('incomplete carrier pair')
    yield k,*ca,'carriers'


def collect(base,out):
    folder=out/'bundle'
    folder.mkdir()
    carriers=defaultdict(list)
    for r in read(out/'carriers.tsv.gz'):
        carriers[r['assembly']].append(r)
    obs,seqs,edges=[],{},[]
    groups=defaultdict(list)
    byid={r['locus_id'] for v in carriers.values() for r in v}
    write(folder/'alerts.tsv',ALERT,warnings(base,out,byid))
    idx=0
    for sp,t in [*GCA.items(),*GCF.items(),*U.items(),('dm6','dm6')]:
        te=index(annotation(base,t,sp))
        genes=index(exons(base,t,sp))
        original=defaultdict(list)
        def add(k,c,a,b,z,l,seq,r,role,match,name):
            nonlocal idx
            idx+=1
            u='C%07d'%idx+('.'+name if role=='carrier' else '')
            seqs[u]=(l,seq,r)
            left,right=words(l[:-10]),words(r[10:])
            row=[k,u,t,c,a,b,z,role,match]
            group=groups[k]
            ext=0
            if role=='copy':
                for h in carriers[t]:
                    if h['locus_id']==k:
                        ext=max(ext,int(h['left'][-12:]==l[-12:])+int(h['right'][:12]==r[:12]))
            group.append(row+[left,right])
            obs.append(row+[len(left),len(right),*metadata(t,c,a,b,te,genes),ext])
        for h in carriers[t]:
            k,c,a,b,z=h['locus_id'],h['contig'],int(h['start']),int(h['end']),h['strand']
            add(k,c,a,b,z,h['left'],h['body'],h['right'],'carrier',b-a,h['species'])
            original[k,c].append((a,b))
        if t not in U.values():
            jobs=[]
            for mode,k,v in parse_hits(out,t):
                if mode=='X':
                    continue
                c,a,b,z,m=v
                a,b=int(a),int(b)
                if not any(a<y and b>x for x,y in original[k,c]):
                    jobs.append((c,a,b,z,(k,int(m))))
            for c,a,b,z,(k,m),l,seq,r in physical(assembly(base,t),jobs):
                add(k,c,a,b,z,l,seq,r,'copy',m,'.')
        print(t,len(obs),flush=True)
    for k in sorted(groups):
        edges.extend(graph(groups[k]))
    write(folder/'records.tsv.gz',OBS,obs)
    write(folder/'edges.tsv.gz',EDGES,edges)
    return seqs


def score(folder,target,seqs=None):
    target.mkdir(exist_ok=True,parents=True)
    meta={}
    carriers=Counter()
    for r in read(folder/'records.tsv.gz'):
        k,u=r['locus_id'],r['sample']
        a,b=int(r['start']),int(r['end'])
        if (list(r)!=OBS or u in meta or not 120<=a<b or not 4*(b-a)<=5*int(r['match'])<=5*(b-a)
                or r['strand'] not in ('+','-') or r['role'] not in ('copy','carrier')
                or any(r[c] not in ('0','1') for c in ('exon','covered','direct_veto'))):
            raise ValueError('invalid nomination '+u)
        meta[u]=r
        carriers[k]+=r['role']=='carrier'
    if not carriers or set(carriers.values())!={2}:
        raise ValueError('incomplete carrier set')
    alerts={r['locus_id']:r for r in read(folder/'alerts.tsv')}
    if alerts.keys()!=carriers.keys():
        raise ValueError('inconsistent alert set')
    observed=defaultdict(set)
    excess=defaultdict(set)
    for r in read(folder/'counts.tsv.gz'):
        k,t,n=r['locus_id'],r['assembly'],int(r['n'])
        if k not in alerts or t in observed[k] or n<0:
            raise ValueError('bad assembly count')
        observed[k].add(t)
        if n>32:
            excess[k].add(t)
    for k in alerts:
        if (observed[k]!={*GCA.values(),*GCF.values(),'dm6'} or
            alerts[k]['overflow']!=(','.join(sorted(excess[k])) or '.')):
            raise ValueError('unexpected saturation or missing assembly')
    root={k:k for k in meta}
    def find(u):
        while root[u]!=u:
            root[u]=root[root[u]]
            u=root[u]
        return u
    for e in read(folder/'edges.tsv.gz'):
        k,u,v=e['locus_id'],e['sample1'],e['sample2']
        if (e['reason'] not in ('carriers','both','near') or u==v
                or meta[u]['locus_id']!=k or meta[v]['locus_id']!=k):
            raise ValueError('mixed loci')
        a,b=find(u),find(v)
        root[max(a,b)]=min(a,b)
    groups=defaultdict(list)
    for u in meta:
        groups[find(u)].append(u)
    blockrows,panel=[],[]
    tally=defaultdict(Counter)
    for b,entries in sorted(groups.items()):
        rows=[meta[u] for u in entries]
        k=rows[0]['locus_id']
        h=alerts[k]
        host=any(h[w]=='1' for w in ['prior_host','splice','annotation_exon','masked'])
        host=host or any(h[w]!='.' for w in ['decoy','yakuba','ere']) or any(r['exon']=='1' for r in rows)
        veto=h['prior_veto']=='1' or h['veto_reference']!='.' or any(r['direct_veto']=='1' for r in rows)
        sat=h['overflow']!='.' or h['ambiguous']=='1'
        carrier=any(r['role']=='carrier' for r in rows)
        role='carrier' if carrier else 'copy'
        block='B'+b[1:].split('.')[0]
        blockrows.append([k,block,role,len(rows),len({r['assembly'] for r in rows}),int(host),int(veto),int(sat)])
        c=tally[k]
        c['rows']+=len(rows)
        c['independent']+=not carrier
        c['clean']+=not (carrier or veto or host or sat)
        if carrier:
            c['host'],c['veto'],c['saturated']=map(int,[host,veto,sat])
        if seqs is not None:
            for u,r in zip(entries,rows):
                panel.append([*(r[w] for w in OBS[:8]),*seqs[u],block,r['label'],int(host),int(veto),int(sat)])
    if seqs is not None:
        write(folder.parent/'panel.tsv.gz',PANEL,sorted(panel,key=lambda x:(x[0],x[7],x[1])))
    write(target/'blocks.tsv.gz',TAGS,sorted(blockrows))
    rows=[]
    for k,c in sorted(tally.items()):
        rows.append([k,c['rows'],c['rows']-2,c['independent']+1,c['independent'],c['clean'],c['host'],c['veto'],c['saturated']])
    write(target/'summary.tsv',SUMMARY,rows)
    print('Rows',len(meta),'blocks',len(groups),'loci',len(rows),flush=True)


if __name__=='__main__':
    src,dest=map(Path,sys.argv[2:])
    if sys.argv[1]=='live':
        seqs=collect(src,dest)
        score(dest/'bundle',dest/'bundle',seqs)
    else:
        score(src,dest)

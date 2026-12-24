"""Double-probe short-copy screen. Inputs from alpha.15, no phylogenetic labels."""
import csv
import hashlib
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_denovo import fasta, region, rc

PRIMARY = ['droYak2', 'droEre1']
REFSEQ = ['yakGCF', 'ereGCF']
GENOMES = PRIMARY + REFSEQ
REF_FILES = ['GCF_016746365.2_Prin_Dyak_Tai18E2_2.1', 'GCF_003286155.1_DereRS2']
VETO = {'DNAREP1_DM', 'TART_DV'}


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def write(path, fields, data):
    with path.open('w') as f:
        table = csv.writer(f, delimiter='\t', lineterminator='\n')
        table.writerow(fields.split())
        table.writerows(data)


def annotations(fly, genome):
    with (fly/(genome+'.bed')).open() as f:
        for line in f:
            c,x,y,_,_,_,family,_=line.strip().split('\t')
            yield c,int(x),int(y),family


def paths(fly, ref):
    files = [fly/(g+'.fa') for g in PRIMARY]
    for n in REF_FILES:
        path=ref/(n+'.fa')
        files.append(path if path.exists() else ref/(n+'.fna.gz'))
    return dict(zip(GENOMES,files))


def shuffle_pair(y,e,rng):
    # Preserve paired columns where they have the same raw offset and
    # independently permute the unmatched tail of the longer sequence.
    n=min(len(y),len(e))
    idx=list(range(n))
    rng.shuffle(idx)
    def shuffled(s):
        tail=list(s[n:])
        rng.shuffle(tail)
        return ''.join(s[i] for i in idx)+''.join(tail)
    return shuffled(y),shuffled(e)


def prepare(v,fly,ref,out):
    rng=random.Random(563217)
    pos=defaultdict(dict)
    queries=defaultdict(dict)
    digest={}
    for r in rows(v/'mosaic/positions.tsv'):
        k,g=r['locus_id'],r['sample']
        if not k.startswith('U') or g not in PRIMARY:
            continue
        pos[k][g]=(r['contig'],int(r['start']),int(r['end']),r['strand'])
        digest[k,g]=r['digest']
    if len(pos)!=271 or any(set(z)!=set(PRIMARY) for z in pos.values()):
        raise ValueError('unexpected input panel')
    ids=sorted(pos)
    for r in rows(v/'carriers/return/calls.tsv'):
        g,k=r['genome_id'],r['locus_id']
        if g in REFSEQ and k in pos and r['state']=='F' and r['mask']=='.' and r['strong']=='1':
            pos[k][g]=(r['contig'],int(r['start']),int(r['end']),r['strand'])
    for r in rows(v/'splice/features.tsv'):
        k,g=r['locus_id'],r['genome']
        if k=='U000824' and g in REFSEQ and r['feature']=='INTRON':
            c,a,b,z=pos[k][g]
            intron=(r['contig'],int(r['left']),int(r['right']),z)
            if c!=intron[0] or (intron[1]-a,intron[2]-b)!=((-3,-3) if z=='+' else (3,3)):
                raise ValueError('intron and projection disagree')
            pos[k+'I'][g]=intron
    counts=[Counter(f for c,x,y,f in annotations(fly,g) if y-x>=100 and f not in VETO)
            for g in PRIMARY]
    families=[f for f,n in sorted((counts[0]&counts[1]).items(), key=lambda t:(-t[1],t[0]))[:8]]
    labels={}
    files=paths(fly,ref)
    for i,g in enumerate(REFSEQ+PRIMARY):
        dna=fasta(files[g])
        if g in REFSEQ:
            intron=region(dna,*pos['U000824I'][g])
            if len(intron)!=55 or not (intron.startswith('CT') and intron.endswith('AC')):
                raise ValueError('unexpected oriented splice boundaries')
            queries['U000824I'][PRIMARY[i]]=intron
            del dna
            continue
        for k in ids:
            c,x,y,z=pos[k][g]
            window=region(dna,c,x-120,y+120,z)
            if hashlib.sha256(window.encode()).hexdigest()!=digest[k,g]:
                raise ValueError('failed genomic verification')
            queries[k][g]=window[120:-120]
            for suffix,flank in [('L',window[65:120]),('R',window[-120:-65])]:
                queries[suffix+k][g]=flank
        c,x,y,z=pos['U000824'][g]
        expected=queries['U000824I'][g]
        offsets=[d for d in range(-12,13) if sum(a!=b for a,b in zip(
            region(dna,c,x+d,y+d,z),expected))<=2]
        if len(offsets)!=1:
            raise ValueError('splice allele has no unique source')
        d=offsets[0]
        pos['U000824I'][g]=(c,x+d,y+d,z)
        adjusted=region(dna,c,x+d,y+d,z)
        if not (adjusted.startswith('CT') and adjusted.endswith('AC')):
            raise ValueError('missing splice boundaries in old assembly')
        queries['U000824I'][g]=adjusted
        if g==PRIMARY[0]:
            # The two probe versions are synthetic, from a single annotated repeat.
            for j,family in enumerate(families):
                selected=[]
                hits=sorted((x-y,c,x,y) for c,x,y,f in annotations(fly,g) if f==family and y-x>=100)
                for _,ctg,a,b in hits:
                    center=(a+b)//2
                    if any(c0==ctg and abs(center-p)<=50000 for c0,p in selected):
                        continue
                    if center<150 or center+150>len(dna[ctg]):
                        continue
                    win=region(dna,ctg,center-147,center+148)
                    if set(win)-set('ACGT'):
                        continue
                    s=win[120:-120]
                    t=''.join(rng.choice(sorted(set('ACGT')-{base})) if p in (11,23,35,47) else base
                              for p,base in enumerate(s))
                    k='P%03d'%(4*j+len(selected))
                    labels[k]=family
                    pos[k][g]=(ctg,center-27,center+28,'+')
                    queries[k]=dict(zip(PRIMARY,[s,t]))
                    selected.append((ctg,center))
                    if len(selected)==4:
                        break
                if len(selected)!=4:
                    raise ValueError('insufficient annotated controls')
        del dna
    for k in ids+['U000824I']:
        queries['D'+k]=dict(zip(PRIMARY,shuffle_pair(*(queries[k][g] for g in PRIMARY),rng)))
    with (out/'queries.tsv').open('w') as f:
        for k,q in sorted(queries.items()):
            print(k,*(q[g] for g in PRIMARY),sep='\t',file=f)
    write(out/'source.tsv','locus_id genome contig start end strand label',
          ((k,g,*z,labels.get(k,'.')) for k,item in sorted(pos.items()) for g,z in sorted(item.items())))
    print('Prepared',len(queries),'probe pairs',families)


def entropy(s):
    x=Counter(s[i:i+3] for i in range(len(s)-2))
    n=sum(x.values())
    return sum(-v/n*math.log2(v/n) for v in x.values())


def flank_words(dna,c,x,y):
    if x<120 or y+120>len(dna[c]):
        return None
    sides=[region(dna,c,x-120,x),region(dna,c,y,y+120)]
    if any(set(s)-set('ACGT') for s in sides):
        return None
    return [{min(w,rc(w)) for w in (s[i:i+9] for i in range(len(s)-8))} for s in sides]


def tsd(dna,c,x,y):
    # Diagnostic only. An HSP endpoint is not necessarily an insertion boundary.
    for n in range(12,4,-1):
        if x<n or y+n>len(dna[c]):
            continue
        left=region(dna,c,x-n,x)
        if len(set(left))>=3 and set(left)<=set('ACGT') and left==region(dna,c,y,y+n):
            return n
    return 0


def load_hits(path,ids):
    import gzip
    results=defaultdict(list)
    totals={}
    with gzip.open(path,'rt') as f:
        for line in f:
            fields=line.rstrip().split('\t')
            if fields[0]=='#':
                if fields[1] in totals:
                    raise ValueError('duplicate summary')
                totals[fields[1]]=int(fields[2])
            else:
                k,c,z,*pair=fields
                results[k].append((c,z,*map(int,pair)))
    if set(totals)!=ids or not results.keys()<=ids:
        raise ValueError('incomplete search')
    for k,n in totals.items():
        if n!=-1 and n!=len(results[k]):
            raise ValueError('wrong number of hits')
    return results,{k for k,n in totals.items() if n==-1}


def overlap(a,b,x,y):
    return min(y,b)-max(x,a)


def annotation_index(fly,g):
    hits=defaultdict(list)
    if g in PRIMARY:
        for c,x,y,f in annotations(fly,g):
            for i in range(x//10000,(y-1)//10000+1):
                hits[c,i].append((x,y,f))
    return hits


def labels_for(index,c,a,b):
    return {f for i in range(a//10000,(b-1)//10000+1) for x,y,f in index.get((c,i),[])
            if overlap(a,b,x,y)>0}


def pair_features(k,q,genome,dna,source,annotation,hits):
    raw=[]
    for c,z,a,b,v,i,x,y,w,j in hits:
        ent=[]
        for probe,start,end,score,offset in zip(q,(a,x),(b,y),(v,w),(i,j)):
            ref=region(dna,c,start,end)
            query=(probe if z=='+' else rc(probe))[offset:offset+end-start]
            if len(ref)!=len(query) or set(ref)-set('ACGT') or sum(
                2 if p==r else -3 for p,r in zip(ref,query))!=score:
                raise ValueError('not an ungapped genomic match')
            ent.extend((entropy(ref),entropy(query)))
        raw.append((min(v,w),min(b-a,y-x),min(ent),c,min(a,x),max(b,y),z))
    # Remove duplicate seeds retaining the strongest hit, not all members
    # of a tandem array as separate evidence.
    chosen=defaultdict(list)
    passing=[]
    base=flank_words(dna,*source[:3]) if source else None
    if base:
        passing.append(base)
    for score,span,h,c,a,b,z in sorted(raw,key=lambda t:(-t[0],-t[1],-t[2],*t[3:])):
        if any(overlap(a,b,x,y)>0 for x,y in chosen[c]):
            continue
        chosen[c].append((a,b))
        labels=labels_for(annotation,c,a,b)
        rep=tsd(dna,c,a,b)
        shared=-1
        distance=overlap(a,b,source[1],source[2]) if source and source[0]==c else -10**12
        if not source and k[0]!='P':
            state='UNPLACED_SOURCE'
        elif distance>0 and z==source[3]:
            state='SOURCE'
        elif distance>=-50000:
            state='NEAR'
        elif score<48 or span<25:
            state='WEAK'
        elif h<3.5:
            state='LOW_COMPLEXITY'
        elif labels&VETO:
            state='MASKED'
        elif not base:
            state='NO_SOURCE_FLANK'
        else:
            flank=flank_words(dna,c,a,b)
            if not flank:
                state='NO_FLANK'
            else:
                shared=max(len(x&y) for pair in passing for x in pair for y in flank)
                if shared>=5:
                    state='HOST'
                else:
                    state='DISTINCT'
                    passing.append(flank)
        yield (k,genome,c,a,b,z,score,span,round(h,5),state,shared,rep,','.join(sorted(labels)) or '.')


def extract(v,fly,ref,out):
    queries={k:(y,e) for k,y,e in (line.split() for line in (out/'queries.tsv').read_text().splitlines())}
    ids=set(queries)
    pos={(r['locus_id'],r['genome']):(r['contig'],int(r['start']),int(r['end']),r['strand'])
         for r in rows(out/'source.tsv')}
    base={r['locus_id']:r['status'] for r in rows(v/'mosaic/real/summary.tsv')}
    excluded=set((v/'mosaic/exclude.txt').read_text().splitlines())
    background,highbg=load_hits(out/'exclude.tsv.gz',ids)
    library,highlib=load_hits(out/'library.tsv.gz',ids)
    meta=[]
    for k,(y,e) in sorted(queries.items()):
        original=k.rstrip('I')
        prev=base.get(original,'.')
        refs={hit[0] for hit in library[k]}
        veto=prev=='EXCLUDED' or bool(refs&excluded or background[k] or k in (highbg|highlib))
        meta.append((k,len(y),len(e),prev,len(background[k]),len(refs&excluded),len(refs-excluded),int(veto)))
    write(out/'probes.tsv','locus_id yak_bp ere_bp prior history excluded_library other_library veto',meta)
    features=[]
    over=[]
    for g,path in paths(fly,ref).items():
        print('Verifying',g,flush=True)
        dna=fasta(path)
        index=annotation_index(fly,g)
        hits,capped=load_hits(out/(g+'.tsv.gz'),ids)
        for k in sorted(ids):
            if k in capped:
                over.append((k,g))
                continue
            original=k[1:] if k[0] in 'DLR' else k
            source=pos.get((original,g))
            if source and k[0] in 'LR':
                c,x,y,z=source
                source=(c,x-55,x,z) if (k[0]=='L')==(z=='+') else (c,y,y+55,z)
            features.extend(pair_features(k,queries[k],g,dna,source,index,hits[k]))
        del dna,index
    write(out/'capped.tsv','locus_id genome',over)
    write(out/'hits.tsv','locus_id genome contig start end strand minimum_score minimum_span '
          'minimum_entropy state shared_words direct_repeat annotations',features)


def score(data,out):
    probes={r['locus_id']:r for r in rows(data/'probes.tsv')}
    hits=defaultdict(list)
    limited=defaultdict(set)
    known={r['locus_id']:r['label'] for r in rows(data/'source.tsv') if r['label']!='.'}
    for r in rows(data/'capped.tsv'):
        limited[r['locus_id']].add(r['genome'])
    for r in rows(data/'hits.tsv'):
        if r['locus_id'] not in probes or r['genome'] not in GENOMES:
            raise ValueError('unrecognized probe or genome')
        hits[r['locus_id'],r['genome']].append(r)
    summaries=[]
    for k,meta in sorted(probes.items()):
        verified=0
        distant=0
        strong=0
        origins=[]
        annotated=[]
        counts=Counter()
        for g in GENOMES:
            sites=hits[k,g]
            remote=[h for h in sites if h['state'] not in ('SOURCE','NEAR','UNPLACED_SOURCE')]
            verified+=any(h['state']=='SOURCE' for h in sites)
            distant+=len(remote)
            credible=[h for h in remote if h['state'] not in ('WEAK','LOW_COMPLEXITY','MASKED')]
            strong+=len(credible)
            counts.update(r['state'] for r in remote)
            annotated.append(sum(known.get(k,'-') in h['annotations'].split(',') for h in credible))
            distinct=defaultdict(list)
            for h in credible:
                if h['state']!='DISTINCT':
                    continue
                c=h['contig']
                x,y=int(h['start']),int(h['end'])
                if all(overlap(x,y,a,b)<-50000 for a,b in distinct[c]):
                    distinct[c].append((x,y))
            origins.append(sum(map(len,distinct.values())))
        if k.startswith('P'):
            state='ANNOTATION_CALIBRATION'
        elif meta['veto']=='1':
            state='EXCLUDED'
        elif limited[k]:
            state='SATURATED'
        elif verified<4:
            state='INCOMPLETE_SOURCE'
        elif min(origins)<2:
            state='INSUFFICIENT_COPIES'
        else:
            state='DISPERSED_REVIEW'
        summaries.append((k,state,verified,distant,strong,counts['LOW_COMPLEXITY'],counts['HOST'],
                          *origins,counts['MASKED'],known.get(k,'.'),*annotated[:2]))
    fields=('locus_id status source_assemblies remote permissive_high low_complexity host '
            'droYak2 droEre1 yakGCF ereGCF masked known_family yak_matching_annotation ere_matching_annotation')
    write(out/'report.tsv',fields,(r for r in summaries if r[0].startswith('U')))
    write(out/'controls.tsv',fields,(r for r in summaries if not r[0].startswith('U')))
    for group in 'UDLRP':
        current=[r for r in summaries if r[0].startswith(group) and r[0] not in {'U000824I','U000885'}]
        print(group,len(current),Counter(r[1] for r in current),[sum(r[i]>0 for r in current) for i in (3,4,5,6,7,8,9,10,13,14)])


if __name__=='__main__':
    {'prepare':prepare,'extract':extract,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

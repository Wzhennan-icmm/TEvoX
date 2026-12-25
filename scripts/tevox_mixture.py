#!/usr/bin/env python3
"""Audit coexisting long and deletion-like spans by sample on an assembled long reference."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import tevox_reads as tr

VERSION='0.5.0-alpha.23'
K=21
ARM=600
MIN_D=24
BITS=bytes.maketrans(b'ACGT',bytes(range(4)))
REV=bytes.maketrans(b'ACGT',b'TGCA')
META='query sample molecule'.split()
INDEX=tr.TARGET+' tlength shift_min shift_max left right reference_sha256'.split()
OBS=('id sample query molecule strand start end mapq left_words right_words observed wide_span '
     'body_matches gap_shift gap_length equivalent pair_exact exact24 raw evidence group decision').split()
PER=('id sample long long_plus long_minus short short_plus short_minus equivalent_short '
     'excluded_groups unverified_long unverified_short shifted_records state').split()
LOCUS='id samples long_supported short_supported mixed unresolved status'.split()


def intervals(path):
    result={}
    for r in tr.table(path,tr.TARGET):
        k,c,a,b=(r[x] for x in tr.TARGET)
        a,b=int(a),int(b)
        if k in result or a<0 or not 100<=b-a<=1000:
            raise ValueError('need unique targets of length 100 to 1000 bp')
        result[k]=c,a,b
    if not result:raise ValueError('empty target list')
    return result


def genome(path):
    name=None
    seq=bytearray()
    with tr.opened(path) as inp:
        for line in inp:
            if line.startswith('>'):
                if name is not None:yield name,bytes(seq)
                cells=line[1:].split()
                if not cells:raise ValueError('missing contig name')
                name=cells[0]
                seq.clear()
            elif line.strip():
                if name is None:raise ValueError('malformed FASTA')
                seq.extend(line.strip().upper().encode('ascii'))
    if name is not None:yield name,bytes(seq)


def encode(word):
    code=0
    for x in word.translate(BITS):
        if x>3:return None
        code=code*4+x
    return code


def count_words(seq,counts):
    # Only track selected words and reverse complements. Reset on Ns.
    last=code=0
    mask=(1<<(2*K))-1
    for i,x in enumerate(seq.translate(BITS)):
        if x>=4:
            last=i+1
            code=0
            continue
        code=((code<<2)|x)&mask
        if i-last>=K-1 and code in counts:counts[code]+=1


def shifts(seq,a,b):
    lo=hi=0
    while a+lo>0 and seq[a+lo-1] in b'ACGT' and seq[a+lo-1]==seq[b+lo-1]:
        lo-=1
    while b+hi<len(seq) and seq[b+hi] in b'ACGT' and seq[b+hi]==seq[a+hi]:
        hi+=1
    return lo,hi


def ranges(positions):
    spans=[]
    for x in positions:
        if spans and x==spans[-1][1]+1:spans[-1][1]=x
        else:spans.append([x,x])
    return ','.join(f'{i}-{j}' for i,j in spans) or '.'


def unpack(text,lo,hi):
    if text=='.':return []
    positions=[]
    for part in text.split(','):
        a,b=map(int,part.split('-'))
        if a<lo or b<a or b>hi or (positions and a<=positions[-1]):
            raise ValueError('invalid host anchor interval')
        positions.extend(range(a,b+1))
    return positions


def build(sites,ref,dest):
    by=defaultdict(list)
    for k,(c,a,b) in sites.items():by[c].append(k)
    info={}
    words={}
    digest=hashlib.sha256()
    seen=set()
    for c,seq in genome(ref):
        if c in seen:raise ValueError('duplicate reference contig')
        seen.add(c)
        digest.update(c.encode()+b'\0')
        digest.update(seq)
        digest.update(b'\0')
        for k in by.get(c,()):
            _,a,b=sites[k]
            if b>len(seq):raise ValueError('target outside reference')
            arms=[]
            for x,y in ((max(0,a-ARM),a-MIN_D),(b+MIN_D,min(len(seq),b+ARM))):
                arm={}
                for j in range(x,y-K+1):
                    w=seq[j:j+K]
                    code=encode(w)
                    if code is None:continue
                    other=encode(w.translate(REV)[::-1])
                    arm[j]=code,other
                    words[code]=words[other]=0
                arms.append(arm)
            info[k]=len(seq),*shifts(seq,a,b),arms
    if set(info)!=set(sites):raise ValueError('missing target contig')
    for c,seq in genome(ref):count_words(seq,words)
    rows=[]
    for k,(n,lo,hi,arms) in sorted(info.items()):
        starts=[ranges(j for j,(u,v) in arm.items() if words[u]+words[v]==1) for arm in arms]
        rows.append([k,*sites[k],n,lo,hi,*starts,digest.hexdigest()])
    tr.write(dest,INDEX,rows)


def anchors(sites,path):
    data={}
    digests=set()
    for r in tr.table(path,INDEX):
        k=r['id']
        a,b,n,lo,hi=(int(r[f]) for f in 'start end tlength shift_min shift_max'.split())
        if (k in data or sites.get(k)!=(r['contig'],a,b) or
                not 0<=a+lo<=a<b<=b+hi<=n or not re.fullmatch('[0-9a-f]{64}',r['reference_sha256'])):
            raise ValueError('invalid host anchor record '+k)
        digests.add(r['reference_sha256'])
        data[k]=(n,lo,hi,unpack(r['left'],max(0,a-ARM),a-MIN_D-K),
                 unpack(r['right'],b+MIN_D,min(n,b+ARM)-K))
    if len(digests)!=1 or set(data)!=set(sites):
        raise ValueError('inconsistent or incomplete host anchors')
    return data


def nonoverlap(words,starts):
    end=-1
    n=0
    for x in starts:
        if x>=end and x in words:
            end=x+K
            n+=1
    return n


def characterize(r,a,b,index):
    """Count exact contiguous host words and the largest near-boundary deletion."""
    tl,lo,hi,left,right=index
    if int(r['tlength'])!=tl:raise ValueError('assembly length mismatch')
    values=tr.score(r,a,b)
    dist,wide,m,state=values[-4:]
    t=int(r['tstart'])
    words=set()
    gaps=[]
    for n,op in re.findall(r'([0-9]+)([=XID])',r['cigar']):
        n=int(n)
        if op=='=' and n>=K:
            words.update(range(max(t,a-ARM),min(t+n-K+1,b+ARM-K+1)))
        if op=='D' and a-100<=t<=b+100:gaps.append((n,t-a))
        if op!='I':t+=n
    count_l,count_r=nonoverlap(words,left),nonoverlap(words,right)
    size,shift=max(gaps,default=(0,0))
    equiv=int(size==b-a and lo<=shift<=hi)
    pair=continuous=0
    if equiv:
        hits=tr.project(r,a,b)
        def exact(x,y):
            pos=[j if j<a+shift else j+(b-a) for j in range(x,y)]
            return int(all(j in hits and hits[j][1] and hits[j][0]==hits[pos[0]][0]+i
                           for i,j in enumerate(pos)))
        pair=exact(a-1,a+1)
        continuous=exact(a-12,a+12)
    evidence='.'
    # A shifted deletion can remove a proximal arm. Retain a warning
    # instead of silently reporting the other reads as uncontested.
    if (state in {'WEAK_ARM','UNCERTAIN_END','UNRESOLVED'}
            and abs(shift)<=100 and abs(size-(b-a))<=10):
        evidence='SHIFTED'
    if state=='LONG':evidence='LONG'
    if (state=='OPPOSING_LENGTH' and abs(dist)<=25 and m*10<=b-a and
            abs(size-(b-a))<=10 and abs(shift)<=10):
        evidence='SHORT'
    return [count_l,count_r,dist,wide,m,shift if size else '.',size,equiv,pair,continuous,state,evidence]


def measure(sites,idx,alignments,metadata):
    by=defaultdict(list)
    for k,(c,a,b) in sites.items():by[c].append((a,k))
    starts={}
    for c in by:
        by[c].sort()
        starts[c]=[a for a,k in by[c]]
    for r in alignments:
        c=r['contig']
        if c not in by:continue
        x,y=int(r['tstart']),int(r['tend'])
        for a,k in by[c][bisect_left(starts[c],x):bisect_right(starts[c],y)]:
            b=sites[k][2]
            if y<b:continue
            q=r['query']
            if q not in metadata:raise ValueError('missing query identity '+q)
            sample,molecule=metadata[q]
            yield dict(zip(OBS,[k,sample,q,molecule,r['strand'],x,y,int(r['mapq']),
                                *characterize(r,a,b,idx[k]),'.','FILTERED']))


def components(rows):
    """Group by molecule or by both nearby endpoints, across both hypotheses."""
    parent=list(range(len(rows)))
    def find(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    seen={}
    active=[]
    for i in sorted(range(len(rows)),key=lambda j:rows[j]['start']):
        r=rows[i]
        j=seen.setdefault(r['molecule'],i)
        parent[find(i)]=find(j)
        active=[j for j in active if r['start']-rows[j]['start']<=20]
        for j in active:
            if abs(r['end']-rows[j]['end'])<=20:parent[find(j)]=find(i)
        active.append(i)
    result=defaultdict(list)
    for i,r in enumerate(rows):result[find(i)].append(r)
    return result.values()


def summarize(key,rows,minimum=2):
    raw={'LONG':'LONG','OPPOSING_LENGTH':'SHORT'}
    counted=Counter()
    rejected=Counter()
    equiv=excluded=0
    shifted=0
    for r in rows:
        if r['evidence']=='SHIFTED' and min(r['left_words'],r['right_words'])>=minimum:
            shifted+=1
            r['decision']='OFFSET_WARNING'
    eligible=[r for r in rows if r['raw'] in raw]
    for group in components(eligible):
        flags={raw[r['raw']] for r in group}
        label=min(r['query'] for r in group)
        valid=[]
        for r in group:
            r['group']=label
            if r['evidence']=='.':r['decision']='IMPRECISE'
            elif min(r['left_words'],r['right_words'])<minimum:r['decision']='WEAK_HOST'
            else:
                r['decision']='DUPLICATE'
                valid.append(r)
        if len(flags)>1 or len({r['strand'] for r in group})>1:
            for r in group:r['decision']='CONFLICT' if len(flags)>1 else 'ORIENTATION'
            valid=[]
        if not valid:
            excluded+=1
            rejected.update(flags)
            continue
        rep=min(valid,key=lambda r:(-r['mapq'],r['query'],r['start'],r['end'],r['strand']))
        rep['decision']='KEEP'
        counted[rep['evidence'],rep['strand']]+=1
        if rep['evidence']=='SHORT':equiv+=rep['equivalent']
    numbers=[]
    good={}
    for x in ('LONG','SHORT'):
        p,n=counted[x,'+'],counted[x,'-']
        numbers.extend([p+n,p,n])
        good[x]=p>0 and n>0 and p+n>=3
    has_l=numbers[0]+rejected['LONG']
    has_s=numbers[3]+rejected['SHORT']
    if all(good.values()):state='MIXED_SPANS'
    elif (has_l and has_s) or shifted:state='REVIEW'
    elif good['LONG']:state='LONG_SUPPORT'
    elif good['SHORT']:state='SHORT_SUPPORT'
    elif has_l or has_s:state='LOW_SUPPORT'
    else:state='UNRESOLVED'
    return [*key,*numbers,equiv,excluded,rejected['LONG'],rejected['SHORT'],shifted,state]


def aggregate(k,results):
    states=Counter(r[-1] for r in results)
    long=states['LONG_SUPPORT']
    short=states['SHORT_SUPPORT']
    mixed=states['MIXED_SPANS']
    remaining=len(results)-long-short-mixed
    status=('BETWEEN_SAMPLES' if long and short else 'REPEATED_MIXTURE' if mixed>=2 else
            'WITHIN_SAMPLE' if mixed else 'REVIEW' if states['REVIEW'] else
            'LONG_OBSERVED' if long else 'SHORT_OBSERVED' if short else 'UNRESOLVED')
    return [k,len(results),long,short,mixed,remaining,status]


def score(sites,samples,rows,dest,minimum=2):
    grouped=defaultdict(list)
    for r in rows:grouped[r['id'],r['sample']].append(r.copy())
    per=[]
    loci=[]
    observations=[]
    for k in sorted(sites):
        site=[]
        for sample in sorted(samples):
            key=k,sample
            records=grouped[key]
            site.append(summarize(key,records,minimum))
            observations.extend(records)
        per.extend(site)
        loci.append(aggregate(k,site))
    tr.write(dest/'observations.tsv',OBS,([r[c] for c in OBS] for r in observations))
    tr.write(dest/'counts.tsv',PER,per)
    tr.write(dest/'loci.tsv',LOCUS,loci)
    return Counter(row[-1] for row in per)


def run(targets,sample_path,index,alignments,dest,minimum=2):
    sites=intervals(targets)
    metadata={}
    for r in tr.table(sample_path,META):
        if r['query'] in metadata or any(r[x]=='.' for x in META):
            raise ValueError('duplicate or missing query metadata')
        metadata[r['query']]=r['sample'],r['molecule']
    if not metadata:raise ValueError('empty sample table')
    idx=anchors(sites,index)
    rows=measure(sites,idx,alignments,metadata)
    return score(sites,{v[0] for v in metadata.values()},rows,dest,minimum)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--targets',type=Path,required=True,help='assembled long intervals, TSV: '+' '.join(tr.TARGET))
    p.add_argument('--samples',type=Path,required=True,help='TSV: '+' '.join(META))
    h=p.add_mutually_exclusive_group(required=True)
    h.add_argument('--reference',type=Path,help='whole assembly FASTA')
    h.add_argument('--anchors',type=Path,help='reuse anchors.tsv for the identical reference and targets')
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--alignments',type=Path)
    g.add_argument('--paf',type=Path)
    g.add_argument('--reads',type=Path)
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--preset',choices=['map-pb','map-ont','map-hifi'],default='map-pb')
    p.add_argument('--min-words',type=int,default=2)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    if args.threads<=0 or args.min_words<2 or (args.reads and not args.reference):
        p.error('need positive threads, at least two host words, and --reference for --reads')
    try:
        if args.output.exists() or args.output.is_symlink():raise ValueError('choose a new output directory')
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            out=Path(tmp)/'result'
            out.mkdir()
            index=args.anchors
            if args.reference:
                index=out/'anchors.tsv'
                build(intervals(args.targets),args.reference,index)
            states=run(args.targets,args.samples,index,tr.placements(args),out,args.min_words)
            out.rename(args.output)
        print('Read spans by sample. No frequency or genotype estimates.',dict(states))
    except (OSError,ValueError,EOFError,tr.csv.Error) as e:p.error(str(e))


if __name__=='__main__':
    main()

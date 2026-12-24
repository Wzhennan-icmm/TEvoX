"""Estimate family coverage using flanking alignments and two out-of-panel references.

All genome coordinates are zero-based, half open. Split mappings reconstruct
an extraction window, never a native length call or an empty-site vote.
"""
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median_low
from tempfile import TemporaryDirectory
import csv
import gzip
import hashlib
import sys
import subprocess

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records, steps
from tevox_relic import write

ANCHORS={'yakuba':('droYak2','chr3L',18646030,18646514),
         'erecta':('droEre1','scaffold_4784',18330587,18331065)}
REL={'orena':'erecta','santomea':'yakuba','teissieri':'yakuba'}
FLANK=1200


def rc(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def project(rows,n,flank):
    # Work in target-plus order. Infer each edge from matching outer bases,
    # permitting the intervening body to be unaligned or differently assembled.
    hits=defaultdict(list)
    for r in rows:
        if int(r[1])!=n:
            raise ValueError('unexpected probe length')
        a,b,x,y=map(int,(r[2],r[3],r[7],r[8]))
        if r[4]=='-':
            a,b=n-b,n-a
        cigar=next(v[5:] for v in r if v.startswith('cg:Z:'))
        alns=list(steps(cigar,a,b,x,y))
        for k,edge,sign in [('L',flank,-1),('R',n-flank,1)]:
            called=[]
            distal=0
            for q,u,t,o,ln in alns:
                if o!='=':
                    continue
                lo,hi=sorted((edge+sign*40,edge+sign*4))
                called.extend([t+edge-q]*max(0,min(hi,u)-max(lo,q)))
                lo,hi=sorted((edge+sign*1000,edge+sign*200))
                distal+=max(0,min(hi,u)-max(lo,q))
            if len(called)<14 or distal<560:
                continue
            center=median_low(called)
            if 4*sum(abs(v-center)<=3 for v in called)<3*len(called):
                continue
            hits[k].append((r[5],r[4],center,min(called),max(called),int(r[11]),distal,
                            'tp:A:P' in r))
    if any(len(hits[k])!=1 for k in ('L','R')):
        raise ValueError('missing or competing arm')
    left,right=hits['L'][0],hits['R'][0]
    if (left[:2]!=right[:2] or left[2]>=right[2] or
            any(not x[7] or not 40<=x[5]<255 for x in (left,right))):
        raise ValueError('incompatible placement')
    return (*left[:2],left[2],right[2],left[3],left[4],right[3],right[4],
            min(left[5],right[5]),left[6],right[6])


def positions(d):
    rows={}
    for g,parent in REL.items():
        with gzip.open(d/(g+'.paf.gz'),'rt') as f:
            x=[r for r in csv.reader(f,delimiter='\t') if r[0]=='A096928.'+parent]
        _,_,a,b=ANCHORS[parent]
        rows[g]=project(x,4400+b-a,2200)
    return rows


def align(base,previous,d):
    d.mkdir(parents=True,exist_ok=True)
    for g in REL:
        (d/(g+'.paf.gz')).write_bytes((previous/(g+'.paf.gz')).read_bytes())
    locations=positions(d)
    print(locations,flush=True)
    for parent,(source,_,_,_) in ANCHORS.items():
        with TemporaryDirectory() as tmp:
            query=Path(tmp)/'query.fa'
            with query.open('w') as f:
                for g,h in locations.items():
                    if REL[g]!=parent:
                        continue
                    _,z,a,b=h[:4]
                    dna=fetch(base/'a9/polarity'/(g+'.fa.gz'),h[0],a,b)
                    print('>'+g,dna if z=='+' else rc(dna),sep='\n',file=f)
            cmd=['minimap2','-cx','asm20','-k13','-w7','--eqx','-p0.4','-N20','-t1',
                 str(base/'fly'/(source+'.fa')),str(query)]
            with gzip.open(d/(parent+'.rev.gz'),'wb') as f:
                f.write(subprocess.check_output(cmd))


def fetch(path,contig,a,b,check=FLANK):
    for c,dna in fasta_records(path):
        if c==contig:
            seq=dna[a-FLANK:b+FLANK].decode()
            if len(seq)!=2*FLANK+b-a or set(seq[FLANK-check:len(seq)-FLANK+check])-set('ACGT'):
                raise ValueError('ambiguous relative sequence')
            return seq
    raise ValueError('missing relative contig')


def locations(d):
    rows=[]
    for g,h in positions(d).items():
        source=REL[g]
        _,c,a,b=ANCHORS[source]
        with gzip.open(d/(source+'.rev.gz'),'rt') as f:
            r=[p for p in csv.reader(f,delimiter='\t') if p[0]==g]
        rev=project(r,2*FLANK+h[3]-h[2],FLANK)
        if rev[0]!=c or rev[1]!='+' or max(abs(rev[2]-a),abs(rev[3]-b))>5:
            raise ValueError('failed arm return')
        rows.append((g,source,*h,*rev))
    return rows


def alignment(q,r):
    cmd=['blastn','-task','blastn','-query',str(q),'-subject',str(r),
         '-dust','no','-word_size','7','-reward','1','-penalty','-1',
         '-gapopen','3','-gapextend','2','-evalue','.05',
         '-outfmt','6 qseqid sseqid qstart qend sstart send bitscore pident qseq sseq evalue']
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as p:
        for row in csv.reader(p.stdout,delimiter='\t'):
            yield row
        if p.wait():
            raise RuntimeError('blastn')


TEMPLATES=('droAna2_187447','droAna2_159722')
SPECIES=(*ANCHORS,*REL)


def copies(fasta):
    data={}
    for key,dna in fasta_records(fasta):
        name,c,a,b,z=key.split(':')
        if int(b)-int(a)!=len(dna) or z not in '+-':
            raise ValueError(name)
        if any(name.startswith(genome+'_') and c==chrom and
               int(a)<=hi+50000 and int(b)>=lo-50000 for genome,chrom,lo,hi in ANCHORS.values()):
            continue
        data[name]=dna.decode() if z=='+' else rc(dna.decode())
    return data


def shuffles(x,rng):
    """Preserve both endpoints, dinucleotides and length via random Euler walks."""
    outgoing=defaultdict(list)
    for a,b in zip(x,x[1:]):
        outgoing[a].append(b)
    while True:
        for v in outgoing.values():
            rng.shuffle(v)
        offsets=Counter()
        chars=[x[0]]
        while len(chars)<len(x):
            c=chars[-1]
            if offsets[c]>=len(outgoing[c]):
                break
            chars.append(outgoing[c][offsets[c]])
            offsets[c]+=1
        if len(chars)==len(x):
            yield ''.join(chars)


def motif(seq,a,b,target):
    """Identity of terminal 12-mers and of the inverted terminal pair."""
    left,right=seq[a:a+12],seq[b-12:b]
    count=lambda x,y:sum(i==j and i in 'ACGT' for i,j in zip(x,y))
    return count(left,target[:12]),count(right,target[-12:]),count(left,rc(right))


def features(base,copy_fa,d):
    import random
    rng=random.Random(180426)
    seqs={}
    for k,(name,c,a,b) in ANCHORS.items():
        seqs[k]=fetch(base/'fly'/(name+'.fa'),c,a,b)
    for k,parent,c,z,a,b,*_ in locations(d):
        dna=fetch(base/'a9/polarity'/(k+'.fa.gz'),c,a,b)
        seqs[k]=dna if z=='+' else rc(dna)
    tir_features(base,seqs,d)
    data=copies(copy_fa)
    active={k:data[k] for k in TEMPLATES}
    # Two nearly full-length ananassae annotations on opposite genomic strands.
    if list(map(len,active.values()))!=[1273,1234]:
        raise ValueError('expected two full out-of-panel templates')
    controls={}
    lengths=[]
    motifs=[]
    for k,seq in seqs.items():
        a,b=FLANK,len(seq)-FLANK
        body=seq[a:b]
        lengths.append((k,len(body),hashlib.sha256(body.encode()).hexdigest()))
        draws=shuffles(body,rng)
        controls[k]=body
        for i in range(1,101):
            controls[k+'.'+str(i)]=next(draws)
        for ref,model in active.items():
            for x in range(-5,6):
                for y in range(-5,6):
                    u,v=a+x,b+y
                    motifs.append((k,ref,x,y,*motif(seq,u,v,model),
                                   int(seq[u-2:u]==seq[v:v+2]=='TA')))
    write(d/'lengths.tsv',['sample','bp','sha256'],lengths)
    write(d/'terminal.tsv','sample reference dx dy left right inverted flanking_TA'.split(),motifs)
    with TemporaryDirectory() as tmp:
        def fa(name,table):
            p=Path(tmp)/name
            with p.open('w') as f:
                for k,v in table.items():
                    print('>'+k,v,sep='\n',file=f)
            return p
        anchors=fa('models.fa',active)
        probes=fa('queries.fa',{**controls,**data})
        # Per-column anonymous equality classes, no nucleotide sequences in the archive.
        columns=defaultdict(dict)
        byhit=[]
        for k,ref,a,b,c,e,bits,ident,x,y,p in alignment(probes,anchors):
            a,b,c,e=map(int,(a,b,c,e))
            if c>=e or float(bits)<30 or b-a+1<30:
                continue
            i,j=a-1,c-1
            pairs=[]
            for s,t in zip(x,y):
                if s in 'ACGT' and t in 'ACGT':
                    lookup=columns[ref,j]
                    code=lookup.setdefault(s,len(lookup))
                    pairs.append(f'{i},{j},{code}')
                i+=s!='-'
                j+=t!='-'
            byhit.append((k,ref,a-1,b,c-1,e,bits,ident,p,';'.join(pairs)))
        with gzip.open(d/'hsp.tsv.gz','wt') as dest:
            w=csv.writer(dest,delimiter='\t',lineterminator='\n')
            w.writerow('query reference a b c e bits identity evalue pairs'.split())
            w.writerows(byhit)
        blind=fa('original.fa',{k:controls[k] for k in SPECIES})
        spans=[]
        for k,ref,a,b,c,e,bits,ident,_,_,p in alignment(blind,blind):
            if k<ref and int(c)<int(e) and float(p)<=1e-5:
                spans.append((k,ref,int(a)-1,b,int(c)-1,e,bits,ident,p))
        write(d/'direct.tsv','q s q0 q1 s0 s1 bits identity evalue'.split(),spans)
        # Historical exclusion retains priority for each new relative.
        veto=defaultdict(list)
        for k,ref,a,b,c,e,bits,ident,_,_,p in alignment(blind,base/'a13/renew/excluded.fa'):
            if float(p)<=1e-5 and int(b)-int(a)+1>=24:
                veto[k].append(ref)
        write(d/'exclusion.tsv',['sample','veto_hits'],[(k,len(veto[k])) for k in SPECIES])


def tir_scan(seq,a,b,width,model):
    def match(x,y):
        return sum(i==j and i in 'ACGT' for i,j in zip(x,y))
    arms=[]
    for delta in range(-25,26):
        t=a+delta
        x=seq[t:t+width]
        arms.append((delta,x,seq[t-2:t]=='TA',match(x,model)))
    best=(-1,)
    right=[]
    ties=0
    pairs=0
    for delta in range(-25,26):
        t=b+delta
        y=rc(seq[t-width:t])
        ta=seq[t:t+2]=='TA'
        right.append((delta,y,ta,match(y,model)))
        if not ta:
            continue
        for dx,x,ok,score in arms:
            if not ok:
                continue
            pairs+=1
            m=match(x,y)
            if m>best[0]:
                ties=0
            if m>=best[0]:
                ties+=1
                best=max(best,(m,-abs(dx)-abs(delta),dx,delta))
    return (pairs,best[0],ties,*(best[2:] if pairs else ['.','.']),
            max(t[3] for t in arms),max(t[3] for t in right))


def tir_features(base,seqs,d):
    # Calibrate on two long genomic copies, not the focal species.
    controls={}
    for key,chrom,a,b,z in [(TEMPLATES[0],'scaffold_12905',486942,488215,'-'),
                             (TEMPLATES[1],'scaffold_13417',2747688,2748922,'+'),
                             ('droAna2_104858','scaffold_13280',349858,351104,'-'),
                             ('droAna2_035717','scaffold_13045',463132,464367,'-')]:
        x=fetch(base/'fly/droAna2.fa',chrom,a,b,check=80)
        controls[key]=x if z=='+' else rc(x)
    width=27
    model=controls[TEMPLATES[0]][FLANK-11:FLANK-11+width]
    outputs=[]
    for k,seq in {**seqs,**controls}.items():
        a,b=FLANK,len(seq)-FLANK
        for off in [0,*range(130,1131,50)]:
            if set(seq[a-off-30:a-off+55]+seq[b+off-55:b+off+30])-set('ACGT'):
                continue
            outputs.append((k,off,*tir_scan(seq,a-off,b+off,width,model)))
    write(d/'tir.tsv',('sample offset TA_pairs best_inverted ties dx dy left_model right_model').split(),outputs)


def chain(rows):
    """Maximum summed bit score on a strictly collinear set of disjoint blocks."""
    dp=[]
    best=(0,())
    for h in sorted(rows,key=lambda r:(r['b'],r['e'],r['a'],r['c'])):
        previous=max((x for x in dp if x[1][-1]['b']<=h['a'] and x[1][-1]['e']<=h['c']),
                     default=(0,()),key=lambda x:x[0])
        current=(previous[0]+h['bits'],previous[1]+(h,))
        dp.append(current)
        if current[0]>best[0]:
            best=current
    return best


def maps(rows):
    mapped={}
    for h in rows:
        for pair in h['pairs'].split(';'):
            i,j,v=map(int,pair.split(','))
            if not (h['a']<=i<h['b'] and h['c']<=j<h['e'] and 0<=v<4) or j in mapped:
                raise ValueError('invalid map')
            mapped[j]=v
    return mapped


def compare(ref,threshold,aligned,g,h):
    shared=aligned[g].keys() & aligned[h].keys()
    if not shared:
        raise ValueError('no shared columns')
    def count(k):
        sites=shared&aligned[k].keys()
        return sum(aligned[g][i]==aligned[k][i] for i in sites),len(sites)
    m,n=count(h)
    rivals=[(k,*count(k)) for k in aligned if k not in SPECIES and k not in TEMPLATES]
    covered=[(k,a,b) for k,a,b in rivals if 10*b>=7*n]
    return (ref,threshold,g,h,n,m,len(covered),sum(a*n>=m*b for _,a,b in covered),
            sum(a>=m for _,a,b in covered),max((a for _,a,b in covered),default=0))


def score(d,out):
    out.mkdir(parents=True,exist_ok=True)
    names='contig strand start end start_lo start_hi end_lo end_hi min_mapq left_far right_far'.split()
    write(out/'placement.tsv',['sample','parent',*names,*['return_'+n for n in names]],locations(d))
    ends=defaultdict(list)
    for t in read(d/'tir.tsv'):
        ends[t['sample']].append(t)
    tails=[]
    for k,lst in ends.items():
        t,*controls=lst
        if t['offset']!='0' or (k in SPECIES and len(controls)!=21):
            raise ValueError('incomplete terminal panel')
        tails.append((*t.values(),sum(int(v['best_inverted'])>=int(t['best_inverted']) for v in controls),
                      len(controls)))
    write(out/'ends.tsv',list(t)+['flanks_ge','draws'],tails)
    grouped=defaultdict(list)
    with gzip.open(d/'hsp.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            for key in 'a b c e'.split():
                row[key]=int(row[key])
            row['bits']=float(row['bits'])
            grouped[row['reference'],row['query']].append(row)
    bp={r['sample']:int(r['bp']) for r in read(d/'lengths.tsv')}
    records,blocks,comparisons,union=[],[],[],[]
    for ref in TEMPLATES:
        for cutoff in (40,30):
            aligned={}
            scores={}
            for (target,k),rows in grouped.items():
                if target!=ref:
                    continue
                value,keep=chain([r for r in rows if r['bits']>=cutoff])
                scores[k]=value
                if '.' in k:
                    continue
                aligned[k]=maps(keep)
                if k in SPECIES:
                    blocks.extend((ref,cutoff,k,*[r[x] for x in ('a','b','c','e','bits','identity','evalue')])
                                  for r in keep)
            for k in SPECIES:
                ge=sum(scores.get(k+'.'+str(i),0)>=scores[k] for i in range(1,101))
                records.append((ref,cutoff,k,bp[k],len(aligned[k]),round(scores[k],2),ge,100))
            for g,h in [('yakuba','erecta'),('erecta','yakuba'),('erecta','orena'),
                        ('orena','yakuba'),('teissieri','orena'),('yakuba','teissieri')]:
                comparisons.append(compare(ref,cutoff,aligned,g,h))
            y,e,o,s,t=(set(aligned[k]) for k in SPECIES)
            yc=(y&s)|(s&t)|(t&y)
            ec=e&o
            union.append((ref,cutoff,len(y|e),len(y|e|o),len(y|e|o|s|t),len(y&e),len((y&o)-e),
                          len((y|s|t)&(e|o)),len(yc&ec),len(y&e&o&s&t)))
    write(out/'coverage.tsv','reference bits sample bp mapped score decoys_ge draws'.split(),records)
    write(out/'blocks.tsv','reference bits sample q_start q_end ref_start ref_end score identity evalue'.split(),blocks)
    write(out/'rivals.tsv',('reference bits query other overlap equal rivals rival_identity_ge '
          'rival_equal_ge rival_max_equal').split(),comparisons)
    write(out/'union.tsv',('reference bits focal_union plus_orena union_5 focal_shared '
          'yak_orena_extra one_per_side two_per_side all_5').split(),union)


if __name__=='__main__':
    {'align':align,'features':features,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

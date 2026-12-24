"""Post hoc check of annotated splice boundaries as an alternative to TE insertion."""
from collections import defaultdict, Counter
import gzip
from pathlib import Path
import sys
from compare import joint, read, joined
from tevox_locate import fasta_records

GCF = {'yakGCF':'GCF_016746365.2_Prin_Dyak_Tai18E2_2.1','ereGCF':'GCF_003286155.1_DereRS2'}
FIELDS='locus_id genome state contig start end feature transcript gene strand left right donor acceptor context'.split()


def rc(dna):
    return dna.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]


def models(path):
    """Build introns between adjacent exons of the same transcript."""
    transcripts=defaultdict(list)
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            r=line.rstrip().split('\t')
            if path.name.endswith('.gff.gz'):
                if r[2]!='exon':
                    continue
                labels=dict(field.split('=',1) for field in r[8].split(';') if '=' in field)
                for transcript in labels.get('Parent','').split(','):
                    if transcript and r[6] in '+-':
                        transcripts[r[0],transcript,labels.get('gene','.'),r[6]].append((int(r[3])-1,int(r[4])))
            else:
                starts,ends=[list(map(int,x.rstrip(',').split(','))) for x in r[9:11]]
                if len(starts)!=len(ends) or len(starts)!=int(r[8]):
                    raise ValueError('inconsistent genePred')
                transcripts[r[2],r[1]+'@'+r[4],r[12],r[3]].extend(zip(starts,ends))
    for (c,t,g,s),intervals in transcripts.items():
        exons=sorted(set(intervals))
        for a,b in exons:
            yield c,t,g,s,'EXON',a,b
        for (_,a),(b,_) in zip(exons,exons[1:]):
            if a<b:
                yield c,t,g,s,'INTRON',a,b


def observations(targets,annotation,path):
    sites=defaultdict(list)
    for r in targets:
        sites[r['contig']].append(r)
    hits=defaultdict(list)
    for c,t,g,s,feature,a,b in models(annotation):
        for r in sites.get(c,[]):
            x,y=int(r['start']),int(r['end'])
            if ((x==y and feature=='EXON' and a<=x<=b) or
                    (x<y and feature=='INTRON' and max(abs(a-x),abs(b-y))<=25)):
                hits[c].append((r,t,g,s,feature,a,b))
    for c,dna in fasta_records(path):
        for r,t,g,s,feature,a,b in hits[c]:
            k=r['locus_id']
            x,y=int(r['start']),int(r['end'])
            donor=acceptor='.'
            if feature=='INTRON':
                core=dna[a:b] if s=='+' else rc(dna[a:b])
                donor,acceptor=core[:2].decode(),core[-2:].decode()
                i,j=a,b
            else:
                i=j=x
            if i<45 or j+45>len(dna):
                continue
            seq=dna[i-45:i]+dna[j:j+45]
            if r['strand']=='-':
                seq=rc(seq)
            yield (k,r['genome_id'],'J' if x==y else 'F',c,x,y,feature,t,g,s,a,b,donor,acceptor),seq


def prepare(old,work,genomes,fly,output):
    output.mkdir()
    samples=read(work/'carriers/return/calls.tsv')
    dm=[r for p in [old/'indels/templates.tsv',work/'carriers/markers.tsv']
        for r in read(p) if r['genome_id']=='dm6' and r.get('mask','.')=='.']
    variants={}
    all_rows=[]
    for genome in ['dm6',*GCF]:
        if genome=='dm6':
            targets,annot,fasta=dm,work/'genomes/dm6.ncbiRefSeq.txt.gz',fly/'dm6.fa'
        else:
            targets=[r for r in samples if r['genome_id']==genome]
            annot=genomes/(GCF[genome]+'_genomic.gff.gz')
            fasta=genomes/(GCF[genome]+'.fna.gz')
        for row,seq in observations(targets,annot,fasta):
            k=row[0]
            if genome=='dm6':
                variants[k]=seq
            score='.'
            if k in variants and genome!='dm6' and row[6]=='INTRON':
                ref=variants[k]
                score=max(sum(a==b and a in b'ACGT' for a,b in zip(
                    ref[8:82],seq[8+i:82+i])) for i in range(-5,6))
            all_rows.append((*row,score))
    joint.write(output/'features.tsv',FIELDS,sorted(all_rows))


def review(r):
    x,y,a,b=[int(r[k]) for k in ('start','end','left','right')]
    if r['feature']=='EXON':
        return x==y and min(x-a,b-x)>=30
    return (r['feature']=='INTRON' and y>x and max(abs(a-x),abs(b-y))<=5
            and (r['donor'],r['acceptor']) in {('GT','AG'),('GC','AG'),('AT','AC')})


def score(data,out):
    mapping=defaultdict(lambda:defaultdict(list))
    for r in read(data/'features.tsv'):
        if review(r):
            mapping[r['locus_id']][r['genome']].append(r)
    result=[]
    for k,obs in sorted(mapping.items()):
        if not k.startswith('U') or not set(obs)&set(GCF):
            continue
        def support(g):
            return any(r['feature']=='INTRON' and r['context']!='.' and int(r['context'])>=56 for r in obs[g])
        continuous=any(r['feature']=='EXON' for r in obs['dm6'])
        verdict='SPLICE_COMPATIBLE' if continuous and all(support(g) for g in GCF) else 'CHECK'
        result.append((k,*(joined({r['gene'] for r in obs[g]}) for g in ('dm6',*GCF)),
                       *(max([int(r['context']) for r in obs[g] if r['context']!='.'],default='.') for g in GCF),verdict))
    joint.write(out/'splice.tsv','locus_id dm6 yakGCF ereGCF yak_matches ere_matches decision'.split(),result)
    print('Splice context',Counter(r[-1] for r in result))


if __name__=='__main__':
    {'prepare':prepare,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

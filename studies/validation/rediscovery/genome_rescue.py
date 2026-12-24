"""Follow up longer single-control discovery intervals with explicit control alignments."""
from collections import defaultdict
import gzip
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_discover import FIELDS,COORDS,fasta_records,read,parse,window,write,orientation,trace,width

W=900
CONTROL=('dm6','droSec1','droSim1')


def candidates(d):
    features=[parse(row) for row in read(d/'features.tsv',FIELDS)]
    for r in read(d/'calls.tsv','locus_id decision controls representative'.split()):
        if r['decision']=='SINGLE':
            p=features[int(r['representative'])-1]
            if min(width(p,'first'),width(p,'second'))>=100:
                yield r['locus_id'],p


def make(d,genomes,fly,out):
    out.mkdir()
    samples={'first':next(genomes.glob('GCA_047112585*.fa')),
             'second':next(genomes.glob('GCA_047116545*.fa'))}
    samples.update({g:fly/(g+'.fa') for g in CONTROL})
    seqs={g:dict(fasta_records(f)) for g,f in samples.items()}
    mapping=[]
    with (out/'probes.fa').open('wb') as f:
        for k,r in candidates(d):
            cut=(r['left_cut']+r['right_cut'])//2
            s=window(seqs[r['control']][r['chrom']],cut,cut,r['first_strand'],W)
            a=window(seqs['first'][r['first_contig']],r['first_start'],r['first_end'],'+',W)
            b=window(seqs['second'][r['second_contig']],r['second_start'],r['second_end'],orientation(r),W)
            ok=bool(s and a and b)
            mapping.append((k,r['control'],int(ok)))
            if ok:
                for name,query in [('N',s[0]+s[2]),('A',a[0]+a[2]),('B',b[0]+b[2]),
                                   ('L',b''.join(a)),('R',b''.join(b))]:
                    f.write(('>'+k+name+'\n').encode()+query+b'\n')
    write(out/'probes.tsv',['locus_id','control','complete'],mapping)


def alignment(row):
    name,n,lo,hi,s,t,nt,a,b,_,_,mq,*tags=row
    n,lo,hi,a,b,mq=map(int,(n,lo,hi,a,b,mq))
    if lo>W-550 or hi<n-W+550:
        return
    if s=='-':
        lo,hi=n-hi,n-lo
    cigar=next(z[5:] for z in tags if z.startswith('cg:Z:'))
    project=trace(cigar,lo,a,hi,b)
    q=n-W
    x,y,_,inner,outer=project(W,q)
    near_start,near_end,*_=project(W-30,q+30)
    if inner<45 or outer<110:
        return
    primary='tp:A:P' in tags and 40<=mq<255 and inner>=55 and outer>=125
    return (t,s,x,y,near_end-near_start-60,inner,outer,int(primary))


def verdict(projected):
    if any(len(projected[tag])>1 for tag in 'NABLR'):
        return 'COMPETITION',0
    if any(not projected[tag] or not projected[tag][0][-1] for tag in 'NAB'):
        return 'UNKNOWN',0
    chrom,strand,x,y,*_=projected['N'][0]
    pos=(x+y)//2
    confirmed=0
    for tag in 'NABLR':
        if not projected[tag]:
            continue
        t,s,a,b,delta,inner,outer,primary=projected[tag][0]
        if t!=chrom or s!=strand or max(abs(a-pos),abs(b-pos))>20:
            return 'DISCORDANT',0
        if abs(delta)>15 or abs(b-a)>15:
            return 'RESIDUE',0
        if tag in 'LR' and primary:
            confirmed+=1
    return 'JOIN',confirmed


def verify(d,project,out):
    out.mkdir(exist_ok=True)
    proposals={k:r for k,r in candidates(d)}
    calls={}
    observed=[]
    for g in CONTROL:
        projected=defaultdict(lambda:defaultdict(list))
        with gzip.open(project/(g+'.paf.gz'),'rt') as f:
            for line in f:
                row=line.rstrip().split('\t')
                match=alignment(row)
                if match:
                    k,tag=row[0][:-1],row[0][-1]
                    projected[k][tag].append(match)
                    observed.append((k,g,tag,*match))
        for k in proposals:
            state,count=verdict(projected[k])
            r=proposals[k]
            if state=='JOIN' and g==r['control']:
                chrom,strand,x,y,*_=projected[k]['N'][0]
                cut=(r['left_cut']+r['right_cut'])//2
                if (chrom,strand,x,y)!=(r['chrom'],r['first_strand'],cut,cut):
                    state,count='DISCORDANT',0
            calls[k,g]=state,count
    write(out/'alignments.tsv','locus_id genome probe contig strand left right delta inner outer primary'.split(),
          sorted(observed))
    report,coords=[],[]
    for k,r in proposals.items():
        joined=[g for g in CONTROL if calls[k,g][0]=='JOIN']
        both=sum(calls[k,g][1]==2 for g in joined)
        if any(calls[k,g][0] not in ('JOIN','UNKNOWN') for g in CONTROL):
            result='CONFLICT'
        elif len(joined)<2 or r['control'] not in joined:
            result='INSUFFICIENT'
        elif both<2:
            result='ARTIFICIAL_ONLY'
        else:
            result='CONTROL_RESCUE'
        report.append((k,r['control'],*(calls[k,g][0] for g in CONTROL),both,result))
        if result in ('CONTROL_RESCUE','ARTIFICIAL_ONLY'):
            for side,name,strand in [('first','yakuba','+'),('second','erecta',orientation(r))]:
                coords.append((k,name,r[side+'_contig'],r[side+'_start'],r[side+'_end'],strand,result,','.join(joined)))
    write(out/'results.tsv',['locus_id','source',*CONTROL,'n_both_full','decision'],report)
    write(out/'coords.tsv',COORDS,coords)


if __name__=='__main__':
    if sys.argv[1]=='make':
        make(*map(Path,sys.argv[2:]))
    elif sys.argv[1]=='verify':
        verify(*map(Path,sys.argv[2:]))
    elif sys.argv[1]=='extract':
        from tevox_discover import extract
        genomes=Path(sys.argv[2])
        extract(Path(sys.argv[3]),{k:dict(fasta_records(next(genomes.glob(acc+'*.fa'))))
                                 for k,acc in [('yakuba','GCA_047112585'),('erecta','GCA_047116545')]})

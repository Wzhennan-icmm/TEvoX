"""Reproject nominated alleles from both species, independently of the discovery seeds."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import sys

from split import Y,E,NEAR,VETO,read,write
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'multihop'))
import renew_score as renew
from tevox_locate import fasta_records, trace, steps

DISTANT=['droAna2','biarmipes','suzukii','eugracilis','takahashii','elegans2','ficusphila','kikkawai','rhopaloa']
TARGETS=NEAR+[Y,E]+DISTANT
FLANK=1500
FOCUS='MARINA'
def rc(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]

def prepare(fly,out):
    locs=defaultdict(list)
    for r in read(out/'screen.tsv'):
        if r['status']!='REMAP':
            continue
        g=r['source']
        o=E if g==Y else Y
        locs[g,r['contig']].append((r['id'],int(r['a']),int(r['b']),'+'))
        locs[o,r['partner']].append((r['id'],int(r['p0']),int(r['p1']),r['relative']))
        if r['label']==FOCUS:
            locs[g,r['contig']].append((FOCUS,int(r['a']),int(r['b']),'+'))
    metadata=[]
    with (out/'full.fa').open('w') as fq,(out/'bodies.fa').open('w') as fb,(out/'marina_copies.fa').open('w') as fc:
        for g in [Y,E,*NEAR,'droAna2']:
            bed=defaultdict(list)
            with (fly/(g+'.bed')).open() as f:
                for line in f:
                    c,a,b,k,_,strand,label,cls=line.split()
                    bed[c].append((int(a),int(b),label,k,strand))
            for c,seq in fasta_records(fly/(g+'.fa')):
                for a,b,label,k,strand in bed[c]:
                    if label==FOCUS:
                        print(f'>{k}:{c}:{a}:{b}:{strand}',seq[a:b].decode(),sep='\n',file=fc)
                for key,a,b,d in locs[g,c]:
                    fqid=key+'.'+g
                    labels=sorted({label for i,j,label,*_ in bed[c] if i<b and j>a})
                    s=seq[max(a-FLANK,0):b+FLANK].decode()
                    if d=='-':
                        s=rc(s)
                    valid=len(s)==2*FLANK+b-a
                    known=valid and all(v in 'ACGT' for v in s[FLANK-80:-FLANK+80])
                    metadata.append([key,g,c,a,b,d,','.join(labels) or '.',int(any(VETO.search(x) for x in labels)),int(valid),int(known)])
                    if valid:
                        print('>'+fqid+'.F',s,'>'+fqid+'.J',s[:FLANK]+s[-FLANK:],sep='\n',file=fq)
                        print('>'+fqid,s[FLANK:-FLANK],sep='\n',file=fb)
    write(out/'meta.tsv','id query contig a b strand labels veto valid known',metadata)


def records(path):
    with gzip.open(path,'rt') as f:
        yield from csv.reader(f,delimiter='\t')

def getmeta(d):
    m={(r['id'],r['query']):r for r in read(d/'meta.tsv')}
    ids=sorted({k for k,_ in m})
    if set(m)!={(k,g) for k in ids for g in (Y,E)}: raise ValueError('incomplete pairs')
    return m,ids

def coverage(row,lo,hi):
    n,q,last,t,end=map(int,(row[1],row[2],row[3],row[7],row[8]))
    if row[4]=='-':q,last=n-last,n-q
    cg=next(x[5:] for x in row if x.startswith('cg:Z:'))
    for x,y,p,op,z in steps(cg,q,last,t,end):
        if op=='I' and abs(x-lo)<=120 and abs(y-hi)<=120:
            yield p,x-lo,y-hi,z

def remap(d):
    m,ids=getmeta(d)
    sizes={k:int(r['b'])-int(r['a']) for k,r in m.items()}
    summaries,details,explore=[],[],[]
    for target in TARGETS:
        by=defaultdict(list)
        events=defaultdict(list)
        for row in records(d/(target+'.paf.gz')):
            k,g,mode=row[0].split('.')
            n=sizes[k,g]
            h=trace(row,n if mode=='F' else 0,(sizes[k,Y]+sizes[k,E])/2,FLANK)
            if h:by[k,g,mode].append(h)
            if k==FOCUS and mode=='F' and int(row[11])>=40 and 'tp:A:P' in row:
                for p,x,y,z in coverage(row,FLANK,FLANK+n):
                    events[g].append((row[5],row[4],p,x,y,z))
        for g in (Y,E):
            for v in events[g]:explore.append((target,g,*v))
        for k in ids:
            calls=[]
            for mode in ('J','F'):
                for g in (Y,E):
                    code,h=renew.single(by[k,g,mode])
                    calls.append((code,h))
                    details.append((k,target,mode,g,code,*([h[x] for x in ('contig','strand','start','end','mapq','body_matches')] if h else ['.']*6)))
            state=renew.judge(calls)
            if target in (Y,E):
                expected=m[k,target]
                good=all(code=='RETAINED' and h['contig']==expected['contig'] and h['strand']==expected['strand']
                         and abs(h['start']-int(expected['a']))<=25 and abs(h['end']-int(expected['b']))<=25
                         for code,h in calls[2:])
                state='RECIPROCAL' if good else 'UNRESOLVED'
            cut=('.', '.', '.')
            if state=='PAIRED':
                h=calls[0][1]
                cut=h['contig'],h['strand'],(h['start']+h['end'])//2
            elif k==FOCUS and len(events[Y])==len(events[E])==1:
                y,e=events[Y][0],events[E][0]
                if y[:2]==e[:2] and abs(y[2]-e[2])<=100:
                    cut=y[:2]+((y[2]+e[2])//2,)
            summaries.append((k,target,state,*cut))
    return summaries,details,explore

def genome(scratch,g):
    for file in (scratch/'fly'/(g+'.fa'),scratch/'a9/polarity'/(g+'.fa.gz'),scratch/'a15/genomes'/(g+'.fa.gz')):
        if file.exists():return file
    raise ValueError(g)

def reverse(scratch,d):
    summaries,_,explore=remap(d)
    print('Exploratory junctions',explore,flush=True)
    print(Counter(r[1] for r in summaries if r[2]=='PAIRED'),flush=True)
    entries=defaultdict(list)
    for k,g,state,c,strand,start in summaries:
        if c!='.':entries[g].append((k,c,strand,start))
    valid=[]
    with (d/'reverse.fa').open('w') as f:
        for g,requests in entries.items():
            for c,seq in fasta_records(genome(scratch,g)):
                for k,chrom,strand,start in requests:
                    if chrom!=c or start<FLANK or start+FLANK>len(seq):continue
                    s=seq[start-FLANK:start+FLANK].decode()
                    if not set(s[FLANK-100:FLANK+100])<=set('ACGT'):continue
                    valid.append((k,g,c,strand,start))
                    print('>'+k+'.'+g,rc(s) if strand=='-' else s,sep='\n',file=f)
    write(d/'reverse.tsv','id genome contig strand cut',valid)

if __name__=='__main__':
    actions={'prepare':prepare, 'reverse':reverse}
    if len(sys.argv)!=4 or sys.argv[1] not in actions:
        raise SystemExit("expected one of "+", ".join(actions)+" and two paths")
    actions[sys.argv[1]](*map(Path,sys.argv[2:]))

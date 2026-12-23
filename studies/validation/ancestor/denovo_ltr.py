"""Calibration with structurally intact repeats. Cross-check annotations after nomination."""
from collections import Counter,defaultdict
from pathlib import Path
import csv
import sys
from denovo_score import table,write
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_denovo as dn

def seeds(d,fly,bed):
    mask=dn.masks(bed)
    loci=[]
    markers=defaultdict(list)
    for g in ['droYak2','droEre1']:
        dna=dn.fasta(fly/(g+'.fa'))
        islands=[]
        for row in sorted(table(d/(g+'.ltr.tsv')),key=lambda r:(r['contig'],int(r['start']))):
            c=row['contig']
            x,y,n,match,dup=[int(row[k]) for k in ['start','end','ltr','matching','dup']]
            if dn.overlaps(mask,g,c,x,y):
                continue
            if not islands or islands[-1][0]!=c or x>=islands[-1][1]:
                islands.append([c,y,[]])
            islands[-1][1]=max(islands[-1][1],y)
            islands[-1][2].append((dup,match,n,x,y))
        for c,_,proposals in islands:
            for dup,match,n,x,y in sorted(proposals,reverse=True):
                body=dn.region(dna,c,x,y)
                if set(body)-set('ACGT') or min(dn.entropy(body[:n]),dn.entropy(body[-n:]))<4:
                    continue
                context=dn.context(dna[c],x,y)
                if not context: continue
                i=len(loci)
                mid=body[(y-x)//2-500:(y-x)//2+500]
                rev=dn.rc(mid)
                words={min(mid[j:j+15],rev[985-j:1000-j]) for j in range(986)}
                if len(words)<500: continue
                for w in words:
                    markers[w].append(i)
                loci.append((g,c,x,y,n,dup,match,len(words),context))
                break
        del dna
    write(d/'intact.tsv','genome_id contig start end ltr dup exact words',(r[:-1] for r in loci))
    counts=Counter()
    for ids in markers.values():
        for i,x in enumerate(ids):
            for y in ids[i+1:]:
                counts[x,y]+=1
    del markers
    edges=[]
    for (i,j),n in sorted(counts.items()):
        g,c,a,b,l,dup,t,h,f=loci[i]
        u,v,x,y,p,d2,s,k,flank=loci[j]
        if min(b-a,y-x)<.90*max(b-a,y-x) or n<.30*max(h,k): continue
        if g==u and dn.proximity(c,a,b,v,x,y,50000): continue
        if dn.shared(f,flank): continue
        edges.append((i,j,n))
    write(d/'related.tsv','left_index right_index shared',edges)
    # Labels and overlaps are diagnostics, never used in nominations.
    labels=[]
    lookup=defaultdict(list)
    for i,(g,c,a,b,*_) in enumerate(loci): lookup[g,c].append((i,a,b))
    for g in ['droYak2','droEre1']:
        with (fly/(g+'.bed')).open() as f:
            for c,a,b,ref,_,_,family,kind in csv.reader(f,delimiter='\t'):
                if kind!='LTR': continue
                a,b=int(a),int(b)
                for i,x,y in lookup[g,c]:
                    if x>=b: break
                    if a<y: labels.append((i,ref,family,max(x,a),min(y,b)))
    write(d/'annotations.tsv','index ref label start end',labels)

def classify(d,out):
    loci=table(d/'intact.tsv')
    parent=list(range(len(loci)))
    def find(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    independent=set()
    for r in table(d/'related.tsv'):
        a,b=map(int,[r['left_index'],r['right_index']])
        if loci[a]['genome_id']==loci[b]['genome_id']: independent.update((a,b))
        x,y=sorted((find(a),find(b)))
        parent[y]=x
    annotations=defaultdict(list)
    for r in table(d/'annotations.tsv'):
        annotations[int(r['index'])].append(r)
    gaps=defaultdict(list)
    for panel in ['all','long','old']:
        for r in table(d/'positions'/(panel+'.tsv')):
            gaps[r['genome_id'],r['contig']].append((r['locus_id'],int(r['start']),int(r['end'])))
    result=[]
    for i in sorted(independent):
        r=loci[i]
        x,y=int(r['start']),int(r['end'])
        bases=set()
        for t in annotations[i]:
            bases.update(range(int(t['start']),int(t['end'])))
        overlap=[k for k,a,b in gaps[r['genome_id'],r['contig']] if x<b and y>a]
        result.append([find(i),i,*r.values(),len(bases),int(2*len(bases)>=y-x),
                       ','.join(sorted({z['label'] for z in annotations[i]})) or '.',','.join(overlap) or '.'])
    write(out/'calibration.tsv','cluster index genome_id contig start end ltr dup exact words ltr_bp half_ltr labels gap_overlap',result)
    print('intact regions',len(loci),'dispersed',len(result),'clusters',len({r[0] for r in result}),
          'LTR half covered',sum(r[-3] for r in result),'gap intersections',sum(r[-1]!='.' for r in result))

if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3])
    if len(sys.argv)==5:
        seeds(d,*map(Path,sys.argv[3:]))
    classify(d,out)

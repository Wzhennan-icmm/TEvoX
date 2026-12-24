"""Seedless audit of both annotated U000824 alleles and the random scaffold."""
from copies import PRIMARY, GENOMES, Path, fasta, random, rc, region, rows, shuffle_pair, sys, write
from collections import defaultdict
import gzip


def prepare(out):
    q=[s.split() for s in (out/'queries.tsv').read_text().splitlines() if s.startswith('U000824I\t')]
    [(k,y,e)]=q
    rng=random.Random(761238)
    with (out/'focus.tsv').open('w') as f:
        print(k,y,e,sep='\t',file=f)
        for i in [1,2]:
            a,b=shuffle_pair(y[5:-5],e[5:-5],rng)
            print('decoy'+str(i),y[:5]+a+y[-5:],e[:5]+b+e[-5:],sep='\t',file=f)


def ending_distance(probe,text):
    """Independent scalar check. Minimize Levenshtein to a suffix of text."""
    state=list(range(len(probe)+1))
    for c in text:
        if c not in 'ACGT':
            state=list(range(len(probe)+1))
            continue
        values=[0]
        for i,w in enumerate(probe):
            values.append(min(values[i]+1,state[i+1]+1,state[i]+int(w!=c)))
        state=values
    return state[-1]


def rival(dna,source,out):
    # Follow the exact left-flank copy, not the competing full scaffold name.
    rivals=[r for r in rows(out/'hits.tsv') if r['locus_id']=='LU000824'
            and r['genome']=='droYak2' and r['contig']=='chr3L_random']
    if len(rivals)!=1 or rivals[0]['strand']!='-':
        raise ValueError('left rival not verified')
    c,a,_=source
    match=rivals[0]
    other=match['contig']
    # Left probe ends with the first base immediately outside the intron on its right.
    pos=int(match['end'])-55
    primary=region(dna,c,a-1000,a+2500)
    competing=region(dna,other,pos-2500,pos+1000,'-')
    before=sum(a==b and a in 'ACGT' for a,b in zip(primary[:1000],competing[:1000]))
    gap=competing.index('N',1000)
    resume=next(i for i in range(gap,len(competing)) if competing[i]!='N')
    prefix=sum(a==b and a in 'ACGT' for a,b in zip(primary[1000:gap],competing[1000:gap]))
    distal=competing[resume:resume+1000]
    # A constant local shift chosen on these 1,000 bases is descriptive only.
    matches,start=max((sum(a==b and a in 'ACGT' for a,b in zip(primary[j:j+1000],distal)),j)
                      for j in range(1000,2501))
    if before<950 or matches<950 or gap>=1055:
        raise ValueError('scaffold context changed')
    write(out/'rival.tsv','source start alternate strand inferred_end left_matches_1000 prefix_bp '
          'prefix_matches unknown_bp downstream_offset downstream_matches_1000',
          [(c,a,other,'-',pos,before,gap-1000,prefix,resume-gap,start-1000,matches)])


def extract(fly,ref,excluded,library,out):
    from copies import paths, annotation_index, labels_for
    profiles={k:[y,e] for k,y,e in (line.split() for line in (out/'focus.tsv').read_text().splitlines())}
    origins={r['genome']:(r['contig'],int(r['start']),int(r['end']))
             for r in rows(out/'source.tsv') if r['locus_id']=='U000824I'}
    files=paths(fly,ref)
    files.update(exclude=excluded,library=library)
    masks={r[3]:r[6] for g in PRIMARY+['droAna2','dm6','droSec1','droSim1']
           for r in (line.split() for line in (fly/(g+'.bed')).read_text().splitlines())}
    verified=[]
    for g,path in files.items():
        dna=fasta(path)
        if g=='droYak2':
            rival(dna,origins[g],out)
        if g=='exclude' and len(dna)!=52585 or g=='library' and len(dna)!=5306:
            raise ValueError('incomplete exclusion or reference library')
        annotation=annotation_index(fly,g)
        with gzip.open(out/(g+'.edit.gz'),'rt') as f:
            for line in f:
                k,c,end,z,y,e=line.split()
                b=int(end)
                s=region(dna,c,max(0,b-73),b)
                dist=[ending_distance(q if z=='+' else rc(q),s) for q in profiles[k]]
                if dist!=[int(y),int(e)] or max(dist)>18:
                    raise ValueError('distance replication failed')
                state='REMOTE'
                if g in origins:
                    ctg,i,j=origins[g]
                    if ctg==c and i-50000<=b<=j+50000:
                        state='SOURCE' if i<=b<=j+18 else 'NEAR'
                else:
                    state='REFERENCE'
                anno=','.join(sorted(labels_for(annotation,c,max(0,b-55),b))) or '.'
                if g=='exclude':
                    anno=masks[c]
                verified.append((k,g,c,b,z,*dist,state,anno))
        del dna
    write(out/'edits.tsv','query target contig end strand yak_edits ere_edits location nearby_annotation',verified)


def score(data,out):
    best=defaultdict(list)
    for r in rows(data/'edits.tsv'):
        a,b=int(r['yak_edits']),int(r['ere_edits'])
        best[r['query'],r['target']].append((max(a,b),a+b,r['contig'],int(r['end']),r['location']))
    scores=[]
    for k in ('U000824I','decoy1','decoy2'):
        for g in GENOMES+['exclude','library']:
            selected=defaultdict(list)
            source=[]
            total=[]
            for edits,_,c,p,state in sorted(best[k,g]):
                if state=='SOURCE':
                    source.append(edits)
                elif state!='NEAR' and not any(abs(p-t)<=73 for t in selected[c]):
                    selected[c].append(p)
                    total.append(edits)
            scores.append((k,g,min(source,default='.'),min(total,default='.'),sum(d<=14 for d in total),len(total)))
    write(out/'focus-summary.tsv','query target source_min other_min other_14 other_18',scores)
    print('Seedless screen:',scores[:6])


if __name__=='__main__':
    {'prepare':prepare,'extract':extract,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

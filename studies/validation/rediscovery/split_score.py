"""Recompute all conservative and exploratory checks from compact alignment files."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
from split import Y,E,NEAR,read,write
from split_follow import TARGETS,DISTANT,FOCUS,FLANK,getmeta,records,remap,trace,renew

def references(d,source):
    hit={r[1] for mode in ('yes','no') for r in records(d/('library.'+mode+'.tsv.gz'))}
    rows=read(source)
    found=[r for r in rows if r['reference'] in hit]
    if len(found)!=len(hit):
        raise ValueError('library map incomplete')
    write(d/'families.tsv',rows[0].keys(),(r.values() for r in found))

def signal(d,m):
    refs={r['reference']:r for r in read(d/'families.tsv')}
    blocked=defaultdict(set)
    hits=defaultdict(set)
    for mode in ('yes','no'):
        for row in records(d/f'excluded.{mode}.tsv.gz'):
            if int(row[10])>=24 and float(row[8])<=1e-5:
                blocked[row[0].split('.')[0]].add('EXCLUDED')
        for row in records(d/f'library.{mode}.tsv.gz'):
            k,g=row[0].split('.')
            ref=refs[row[1]]
            if int(row[10])<24 or float(row[8])>1e-5:continue
            if ref['excluded']=='1':
                blocked[k].add('LIBRARY')
            elif mode=='yes' and int(row[10])>=70:
                hits[k,g].add((ref['family'],(int(row[6])<int(row[5]))^(ref['strand']=='-')))
    for (k,_),r in m.items():
        if r['veto']=='1':
            blocked[k].add('LABEL')
        if r['known']=='0':
            blocked[k].add('UNKNOWN')
    bodies=defaultdict(float)
    for row in records(d/'bodies.yes.tsv.gz'):
        k,g=row[0].split('.')
        l,h=row[1].split('.')
        if k==l and g!=h and int(row[6])>int(row[5]) and float(row[8])<=1e-5:
            length=int(m[l,h]['b'])-int(m[l,h]['a'])
            cov=min((int(row[4])-int(row[3])+1)/int(row[2]),(int(row[6])-int(row[5])+1)/length)
            bodies[k]=max(bodies[k],cov)
    return blocked,hits,bodies

def backwards(d,m,states):
    valid={(r['id'],r['genome']):(r['contig'],r['strand'],int(r['cut'])) for r in read(d/'reverse.tsv')}
    for k,g,state,*coords in states:
        if (k,g) in valid and tuple(coords)!=valid[k,g]:
            raise ValueError('unexpected return coordinates')
    out=[]
    passed=Counter()
    for target in (Y,E):
        by=defaultdict(list)
        for row in records(d/(target+'.rev.paf.gz')):
            k,g=row[0].split('.')
            r=m[k,target]
            h=trace(row,0,int(r['b'])-int(r['a']),FLANK)
            if h:by[k,g].append(h)
        for k,g in valid:
            r=m[k,target]
            code,h=renew.single(by[k,g])
            good=bool(code=='RETAINED' and h['contig']==r['contig'] and h['strand']==r['strand']
                      and abs(h['start']-int(r['a']))<=25 and abs(h['end']-int(r['b']))<=25)
            out.append((k,g,target,code,int(good),*([h[x] for x in ('contig','strand','start','end')] if h else ['.']*4)))
            passed[k,g]+=good
    return out,passed

def score(d,out):
    m,ids=getmeta(d)
    if set(ids)!={FOCUS}|{r['id'] for r in read(out/'screen.tsv') if r['status']=='REMAP'}:
        raise ValueError('unmatched nominees')
    states,audit,gaps=remap(d)
    write(out/'states.tsv','id target verdict contig strand cut',states)
    write(out/'audit.tsv','id target mode query code contig strand a b mapq body_matches',audit)
    write(out/'longgaps.tsv','target query contig strand cut left_offset right_offset length',gaps)
    back,valid=backwards(d,m,states)
    write(out/'back.tsv','id genome target code pass contig strand a b',back)
    blocked,hits,bodies=signal(d,m)
    calls={(k,g):s for k,g,s,*_ in states}
    rows=[]
    for k in ids:
        common=sorted({h[0] for h in hits[k,Y]&hits[k,E]})
        paired=[g for g in NEAR+DISTANT if calls[k,g]=='PAIRED']
        confirmed=[g for g in paired if valid[k,g]==2]
        near=sum(g in NEAR for g in confirmed)
        groups={dict(suzukii='biarmipes',rhopaloa='elegans2').get(g,g) for g in confirmed if g in DISTANT}
        reciprocal=sum(calls[k,g]=='RECIPROCAL' for g in [Y,E])
        reasons=list(sorted(blocked[k]))
        if not common:reasons.append('NO_COMMON_FAMILY')
        if bodies[k]<.5:reasons.append('BODY')
        if reciprocal<2:reasons.append('CARRIERS')
        if near<2:reasons.append('NEAR')
        if len(groups)<2:reasons.append('DISTANT')
        if any(calls[k,g] in ('RETAINED','DISCORDANT','COMPETITION') for g in NEAR+DISTANT):
            reasons.append('CONFLICT')
        rows.append((k,','.join(common) or '.',f'{bodies[k]:.3f}',reciprocal,','.join(paired) or '.',
                     ','.join(confirmed) or '.',near,len(groups),','.join(reasons) or 'REVIEW'))
    write(out/'decision.tsv','id family body_fraction carrier_directions paired returned near distant_groups reasons',rows)
    print('Annotation starts only',Counter(tuple(r[i] for i in (3,6,7)) for r in rows if r[0]!=FOCUS))
    print('Diagnostics',rows[-1])
    copies=[]
    for row in records(d/'control.marina_copies.tsv.gz'):
        k,g,*shuffled=row[0].split('.')
        s,c,a,b,direction=row[1].split(':')
        host=s.rsplit('_',1)[0]
        known=host in (Y,E) and c==m[k,host]['contig'] and int(b)>int(m[k,host]['a'])-50000 and int(a)<int(m[k,host]['b'])+50000
        if known:continue
        copies.append((*row,int(shuffled!=[]),int((direction=='+')==(int(row[6])>int(row[5])))))
    write(out/'copies.tsv','q s qlen q0 q1 s0 s1 bits evalue ident length shuffled agrees',copies)
    print('Dispersed',Counter((r[0],r[-1]) for r in copies))
    print('Outer hits',[(r[0],r[1],r[3],r[4]) for r in records(d/'control.outer.tsv.gz')][:25])

    compare_copies(copies,out)
    distant_windows(d,out)

def compare_copies(copies,out):
    """Test registration at other annotations. An annotation is not an independent event."""
    spans=defaultdict(lambda:defaultdict(list))
    for r in copies:
        if r[-2] or not r[-1]:
            continue
        lo,hi=sorted((int(r[5]),int(r[6])))
        spans[r[1]][r[0].split('.')[1]].append((lo,hi))
    paired=[]
    for annotation,pair in sorted(spans.items()):
        gene,c,x,z,strand=annotation.split(':')
        species=gene.rsplit('_',1)[0]
        overlap=max((min(h1,h2)-max(l1,l2)+1 for l1,h1 in pair[Y] for l2,h2 in pair[E]),default=0)
        paired.append((annotation,species,int(bool(pair[Y])),int(bool(pair[E])),max(0,overlap)))
    write(out/'registration.tsv','annotation species yakuba erecta max_overlap_bp',paired)
    print('Annotation matches, yakuba / erecta',sum(r[2] for r in paired),sum(r[3] for r in paired))
    print('At least 70 bp in common',Counter(r[1] for r in paired if r[-1]>=70))

def distant_windows(d,out):
    # A local gap-length comparison is descriptive, never a call or a recovered allele.
    hits=defaultdict(list)
    for r in records(d/'outer.outer.tsv.gz'):
        if r[0] in NEAR and r[1] in DISTANT and int(r[10])>=400 and int(r[6])>int(r[5]):
            hits[r[0],r[1]].append(tuple(map(int,r[3:7])))
    results=[]
    for g in NEAR:
        for target in DISTANT:
            blocks=hits[g,target]
            left=max((b for b in blocks if b[1]<3000),key=lambda b:b[1],default=None)
            right=min((b for b in blocks if b[0]>3000),key=lambda b:b[0],default=None)
            values=['.']*7
            if left and right and right[2]>left[3]:
                q=right[0]-left[1]-1
                s=right[2]-left[3]-1
                values=[left[1],right[0],left[3],right[2],q,s,s-q]
            results.append((g,target,*values))
    write(out/'spacing.tsv','near target q_left_end q_right_start s_left_end s_right_start q_gap s_gap difference',results)

if __name__=='__main__':
    actions={'references':references, 'score':score}
    if len(sys.argv)!=4 or sys.argv[1] not in actions:
        raise SystemExit("expected one of "+", ".join(actions)+" and two paths")
    actions[sys.argv[1]](*map(Path,sys.argv[2:]))

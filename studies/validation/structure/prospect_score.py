"""Replay relative mapping diagnostics and the host-window comparison."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
from prospect_map import PARENT,REL,HEAD,read,write,hits,forwards,resolve
from prospect_repeat import SHIFTS


def status(r,h,back,other):
    if h is None:
        return 'UNPLACED'
    if back is None:
        return 'NO_RETURN'
    if (back[4]!=r['contig'] or back[5]!=r['strand'] or
            max(abs(int(r[col])-back[i]) for col,i in (('start',8),('end',9)))>5):
        return 'RETURN_MISMATCH'
    if other and (other[4:6]!=h[4:6] or
                  max(abs(h[i]-other[i]) for i in (8,9))>8 or
                  {h[-1],other[-1]}=={'F','J'}):
        return 'CROSS_CONFLICT'
    if h[9]==h[8] and h[-1]=='J' and other and other[-1]=='J':
        return 'SHORT_CONTEXT'
    if h[9]>h[8] and h[-1]==back[-1]=='F':
        return 'LONG_CONTEXT'
    return 'VARIABLE_CONTEXT'


def audit(origin,src,out):
    forward=forwards(src,out)
    lengths={(k,t):h[9]-h[8] for (k,s,t),(_,h) in forward.items() if REL[t]==s and h}
    rev=defaultdict(list)
    for g in PARENT:
        for h in hits(src/(g+'.rev.gz'),g,lengths):
            if REL[h[1]]!=g:
                raise ValueError('unexpected return')
            rev[h[0],h[1]].append(h)
    write(out/'return.tsv',HEAD,(h for records in rev.values() for h in records))
    cols=('locus_id prior relative parent placement return cross_placement contig strand left right '
          'span parent_span native return_native cross_native cross_span diagnosis').split()
    result=[]
    for k in sorted({k for k,g in origin}):
        for t,g in REL.items():
            other,=set(PARENT)-{g}
            r=origin[k,g]
            fcode,h=forward[k,g,t]
            ccode,c=forward[k,other,t]
            bcode,b=resolve(rev[k,t],zero=lengths.get((k,t))==0)
            data=[h[4],h[5],h[8],h[9],h[9]-h[8]] if h else ['.']*5
            result.append([k,r['status'],t,g,fcode,bcode,ccode,*data,int(r['end'])-int(r['start']),
                           h[-1] if h else '.',b[-1] if b else '.',c[-1] if c else '.',
                           c[9]-c[8] if c else '.',status(r,h,b,c)])
    write(out/'relatives.tsv',cols,result)
    return result


def compare_shifts(origin,src,out):
    loci=defaultdict(lambda:defaultdict(dict))
    for r in read(src/'shift.tsv.gz'):
        k,t,d=r['locus_id'],r['target'],int(r['shift'])
        if d in loci[k][t]:
            raise ValueError('duplicate offset')
        loci[k][t][d]=r
    if set(loci)!={k for (k,g),r in origin.items() if r['status']=='GEOMETRY_ONLY'}:
        raise ValueError('missing focal locus')
    parts=[]
    stats=[]
    for k,targets in sorted(loci.items()):
        y,e=[int(origin[k,g]['end'])-int(origin[k,g]['start']) for g in ('yakuba','erecta')]
        table=[]
        units=Counter()
        for t,records in sorted(targets.items()):
            if set(records)!=set(SHIFTS):
                raise ValueError('incomplete shifts')
            scores=[]
            for d in SHIFTS:
                r=records[d]
                a,b=int(r['yakuba_matches']),int(r['erecta_matches'])
                if not (0<=a<=y and 0<=b<=e and 1<=int(r['unit_length'])<=12):
                    raise ValueError('invalid score')
                scores.append(min(a*e,b*y))
            r=records[0]
            units[r['unit_id'],r['unit_length']]+=1
            table.append(scores)
            parts.append([k,t,r['unit_id'],r['unit_length'],r['yakuba_matches'],y,
                          r['erecta_matches'],e,sum(x>=scores[0] for x in scores[1:]),len(scores)-1])
        # Keep the genomic offsets synchronized. The host species are related
        # and are never multiplied as independent samples.
        sums=[sum(row) for row in zip(*table)]
        (unit,length),n=units.most_common(1)[0]
        stats.append([k,len(table),unit,length,n,f'{sums[0]/(len(table)*y*e):.4f}',
                      sum(x>=sums[0] for x in sums[1:]),len(sums)-1])
    write(out/'hosts.tsv',
          'locus_id host unit_id unit_bp yakuba_match yakuba_bp erecta_match erecta_bp ge shifts'.split(),parts)
    write(out/'windows.tsv',
          'locus_id hosts mode_unit mode_bp same_unit mean_lower_identity ge shifts'.split(),stats)


def holdout(src,out):
    stats={r['locus_id']:r for r in read(out/'windows.tsv')}
    bins=defaultdict(dict)
    for r in read(src/'shuffle.tsv'):
        k,t=r['locus_id'],r['relative']
        score,n=int(r['score']),int(r['count'])
        if score in bins[k,t] or n<1:
            raise ValueError('invalid histogram')
        bins[k,t][score]=(n,int(r['observed']),int(r['period']),int(r['span']))
    rows=[]
    family=len(stats)*len(REL)
    for r in read(out/'relatives.tsv'):
        k,t,d=r['locus_id'],r['relative'],r['diagnosis']
        if k not in stats:
            continue
        s=stats[k]
        reason=None
        if 2*int(s['same_unit'])<=int(s['hosts']):
            reason='NO_MAJORITY'
        elif d not in ('LONG_CONTEXT','VARIABLE_CONTEXT'):
            reason='NO_INTERVAL'
        if reason:
            rows.append([k,t,d,reason,*['.']*7])
            continue
        hist=bins.pop((k,t))
        (observed,period,length),={v[1:] for v in hist.values()}
        draws=sum(v[0] for v in hist.values())
        if (str(period)!=s['mode_bp'] or str(length)!=r['span'] or draws!=1999
                or not 0<=observed<=length or min(hist)<0 or max(hist)>length):
            raise ValueError('bad held-out comparison')
        tail=sum(v[0] for i,v in hist.items() if i>=observed)
        p=(tail+1)/(draws+1)
        rows.append([k,t,d,'TESTED',length,period,observed,tail,draws,
                     f'{p:.4f}',f'{min(1,p*family):.4f}'])
    if bins or len(rows)!=family:
        raise ValueError('wrong holdout scope')
    write(out/'holdout.tsv',
          'locus_id relative diagnosis test span period matches ge draws p bonferroni'.split(),rows)


def main(src,out):
    out.mkdir(exist_ok=True,parents=True)
    origin={(r['locus_id'],r['source']):r for r in read(src/'focal.tsv')}
    if len(origin)!=44:
        raise ValueError('incomplete carrier coordinates')
    result=audit(origin,src,out)
    compare_shifts(origin,src,out)
    holdout(src,out)
    print('22 x 3 relative checks',sorted(Counter(r[-1] for r in result).items()))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))

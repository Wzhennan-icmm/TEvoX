"""Independent paired-arm and proximal geometry tests on observed alleles."""
from collections import defaultdict, namedtuple
import gzip
from pathlib import Path
from statistics import median
import sys
from empty_map import read, write, CARRIER, INNER, OUTER, PLUS

ARM_FIELDS = 'locus_id target result contig strand left right sources'.split()
METRICS = ('locus_id target source left right known lscore lmargin l20 l120 l250 '
           'rscore rmargin r20 r120 r250 ym yc em ec').split()
CALL_FIELDS = ('locus_id target state reason rank contig start end strand residue '
               'weak_sources high_sources return_sources').split()

Arm = namedtuple('Arm','contig strand qs qe a b matches length mapq score primary')


def load_paf(path):
    arms=defaultdict(list)
    with gzip.open(path,'rt') as f:
        for line in f:
            r=line.split()
            tags={k.split(':',2)[0]:k.split(':',2)[-1] for k in r[12:]}
            x=Arm(r[5],r[4],int(r[2]),int(r[3]),int(r[7]),int(r[8]),int(r[9]),
                  int(r[10]),int(r[11]),int(tags['AS']),tags['tp']=='P')
            arms[tuple(r[0].split('|'))].append(x)
    return arms


def span(a,b,c,d):
    return max(0,min(b,d)-max(a,c))


def choose(arms,side=None):
    valid=[x for x in arms if x.primary and 30<=x.mapq<=254 and x.matches>=220 and x.length>=300
           and 5*x.matches>=3*x.length and (side is None or
           (4000-x.qe if side=='L' else x.qs)<=1200)]
    if not valid:
        return None,False
    hit=max(valid,key=lambda x:(x.score,x.matches,-x.a))
    for x in arms:
        if x==hit or 10*x.score<7*hit.score:
            continue
        if span(hit.qs,hit.qe,x.qs,x.qe)*2 < min(hit.qe-hit.qs,x.qe-x.qs):
            continue
        if ((x.contig,x.strand)!=(hit.contig,hit.strand)
                or span(x.a,x.b,hit.a,hit.b)*2<min(x.b-x.a,hit.b-hit.a)):
            return None,True
    return hit,False


def predict(hit,side):
    if side=='L':
        return (hit.b if hit.strand=='+' else -hit.a)+250+(4000-hit.qe)
    return (hit.a if hit.strand=='+' else -hit.b)-250-hit.qs


def both(names):
    names=set(names)
    return bool(names & CARRIER) and bool(names - CARRIER)


def joined(names):
    return ','.join(sorted(names)) or '.'


def distal(arms,locus,donors):
    available=[]
    for g in sorted(donors):
        pair=[]
        for side in ('L','R'):
            x,rival=choose(arms.get((locus,g,side),[]),side)
            if rival:
                return ('COMPETITOR','.','.',0,0,'.')
            pair.append(x)
        l,r=pair
        if not l or not r:
            continue
        a,b=predict(l,'L'),predict(r,'R')
        if ((l.contig,l.strand)!=(r.contig,r.strand) or not -800<=b-a<=1200
                or (l.strand=='+' and r.a<l.b) or (l.strand=='-' and l.a<r.b)):
            return ('DISCORDANT','.','.',0,0,'.')
        available.append((g,l.contig,l.strand,a,b))
    if not available:
        return ('NO_PAIR','.','.',0,0,'.')
    src,contigs,strands,left,right=zip(*available)
    if (len(set(contigs))!=1 or len(set(strands))!=1 or max(left)-min(left)>400
            or max(right)-min(right)>400):
        return ('CONFLICT','.','.',0,0,joined(src))
    return ('PAIRED' if both(src) else 'ONE_CLASS',contigs[0],strands[0],
            int(median(left)),int(median(right)),joined(src))


def positions(d):
    tmpl=defaultdict(dict)
    for r in read(d/'templates.tsv'):
        tmpl[r['locus_id']][r['genome_id']]=r
    return tmpl


def extract_arms(d,target,tmpl):
    arms=load_paf(d/(target+'.paf.gz'))
    return [(k,target,*distal(arms,k,set(src)-{target}))
            for k,src in sorted(tmpl.items()) if target not in INNER or target in src]


def read_arms(path):
    return {(r['locus_id'],r['target']):r for r in read(path)}


def passes(r,high):
    thresholds=(125,8,12,70,120) if high else (80,4,10,60,80)
    return all(int(r[s+k])>=v for s in 'lr' for k,v in
               zip(('score','margin','20','120','250'),thresholds))


def state(r,length):
    size=int(r['right'])-int(r['left'])
    if abs(size)<=6:
        return 'J'
    if 0.75*length<=size<=1.30*length:
        for sp in 'ye':
            matches,cols=int(r[sp+'m']),int(r[sp+'c'])
            if matches>=length/2 and matches>=0.75*cols:
                return 'F'
    return '?'


def assign(x,rows,src,returned):
    def reject(reason):
        return ('?',reason,'.',x['contig'],'.','.',x['strand'],'.','.','.','.')
    if x['result']!='PAIRED':
        return reject(x['result'])
    if not rows:
        return reject('TRUNCATED')
    eligible=set(x['sources'].split(','))
    if ({r['source'] for r in rows}!=eligible or len(rows)!=len(eligible)
            or x['target'] in eligible):
        raise ValueError('missing, duplicated or self source')
    length=median(int(src[g]['end'])-int(src[g]['start']) for g in eligible & CARRIER)
    use=[r for r in rows if passes(r,False)]
    if not use:
        return reject('WEAK_CUT')
    if any(r['known']!='1' for r in use):
        return reject('UNKNOWN_BASES')
    a=[int(r['left']) for r in use]
    b=[int(r['right']) for r in use]
    if max(a)-min(a)>10 or max(b)-min(b)>10:
        return reject('ENDPOINT_CONFLICT')
    calls={state(r,length) for r in use}
    if len(calls)!=1:
        return reject('STATE_CONFLICT')
    if calls=={'?'}:
        return reject('RESIDUE')
    high={r['source'] for r in use if passes(r,True)}
    weak={r['source'] for r in use}
    rank='REVIEW'
    if both(high):
        rank='SUPPORTED' if both(returned & high) else 'NEEDS_RETURN'
    left,right=int(median(a)),int(median(b))
    lo,hi=(left,right) if x['strand']=='+' else (-right,-left)
    start,end=(lo,hi) if lo<=hi else ((lo+hi)//2,)*2
    return (next(iter(calls)),rank,rank,x['contig'],start,end,x['strand'],right-left,
            joined(weak),joined(high),joined(returned))


def reciprocal(hits,record,locus,target):
    strand=record['strand']
    a,b=int(record['start']),int(record['end'])
    for side in ('L','R'):
        best,rival=choose(hits.get((locus,target,side),[]))
        if rival or not best or best.strand!=strand or best.contig!=record['contig']:
            return False
        st,en=(a-7000,a-4500) if (side=='L')==(strand=='+') else (b+4500,b+7000)
        if span(best.a,best.b,st,en)<250:
            return False
    return True


def assemble(d,out):
    tmpl=positions(d)
    all_arms=[]
    for g in OUTER+INNER+PLUS:
        all_arms.extend(extract_arms(d,g,tmpl))
    write(out/'distal.tsv',ARM_FIELDS,all_arms)
    calculations=read_arms(out/'distal.tsv')
    proximal=defaultdict(list)
    for r in read(d/'proximal.tsv'):
        k=r['locus_id'],r['target']
        if k not in calculations or calculations[k]['result']!='PAIRED':
            raise ValueError('invalid proximal pair')
        if (r['target']=='droYak2' and r['ym']!='0') or (r['target']=='droEre1' and r['em']!='0'):
            raise ValueError('self body')
        proximal[k].append(r)
    returns={g:load_paf(d/('return_'+g+'.paf.gz')) for g in INNER}
    result=[]
    for k,x in sorted(calculations.items()):
        locus,t=k
        back={g for g in tmpl[locus] if g!=t and reciprocal(returns[g],tmpl[locus][g],locus,t)}
        result.append((*k,*assign(x,proximal[k],tmpl[locus],back)))
    write(out/'calls.tsv',CALL_FIELDS,result)


if __name__=='__main__':
    assemble(*map(Path,sys.argv[1:]))

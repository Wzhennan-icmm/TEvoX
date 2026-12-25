"""Score copy and assembly placement separately from outer background evidence."""
from pao_live import read,write,Path,sys,defaultdict,classify,FOCAL
from collections import Counter


def linked(left,right,copies):
    if len(left)!=1 or len(right)!=1:return 'NO_PAIR','.'
    x,y=left[0],right[0]
    if x['strand']!=y['strand'] or x['contig']!=y['contig']:return 'DISCORDANT','.'
    if x['strand']=='-':x,y=y,x
    a,b=int(x['tend']),int(y['tstart'])
    if a>=b or b-a>70000:return 'BAD_SPAN','.'
    within=[c for c in copies if c['contig']==x['contig'] and
            int(c['tstart'])>=a-20 and int(c['tend'])<=b+20]
    if len(within)!=1:return 'UNRESOLVED','.'
    r=within[0]
    return ('LONG' if r['query']=='full' else 'SHORT'),r


def score(src,out):
    origin={r['id']:r for r in read(src/'origins.tsv')}
    obs={r['id']:r for r in read(src/'observed.tsv')}
    if obs.keys()!=origin.keys():raise ValueError('origin panel mismatch')
    assemblies={r['assembly']:r for r in read(src/'genomes.tsv')}
    profiles=defaultdict(list)
    counts=Counter()
    for r in read(src/'centers.tsv.gz'):
        call=classify(r)
        if not call:raise ValueError('missing Pao boundaries')
        counts[r['target']]+=1
        if call[-1]!='UNRESOLVED':profiles[r['target']].append(r)
    body=[]
    for t in assemblies:
        seen=set()
        for c in profiles[t]:
            tag=c['contig'],classify(c)[-3]
            if tag in seen:raise ValueError('duplicate Pao center')
            seen.add(tag)
        n=sum(r['query']=='full' for r in profiles[t])
        body.append([t,assemblies[t]['species'],counts[t],n,len(seen)-n])
    write(out/'screen.tsv','assembly species raw_spans with_core short'.split(),body)

    wings={r['query']:r for r in read(src/'unmasked.tsv')}
    original={(r['target'],r['query']):r for r in read(src/'anchors.tsv')}
    tests=defaultdict(list)
    for r in read(src/'local.tsv.gz'):
        tests[r['target'],r['query']].append(r)
    targets=sorted({t for t,k in tests})
    covered=defaultdict(set)
    for r in read(src/'library.tsv.gz'):
        covered[r['query']].update(range(int(r['qstart'])-1,int(r['qend'])))
    overlap=defaultdict(set)
    for r in read(src/'outside.tsv.gz'):
        overlap[r['query']].update(range(int(r['qstart'])-1,int(r['qend'])))
    report=[]
    placements=[]
    for k,v in sorted(origin.items()):
        source=v['target']
        keys=[k+'L',k+'R']
        repeat=[len(covered[h]) for h in keys]
        meta=[wings[h] for h in keys]
        anchors=[original[source,h] for h in keys]
        baseline=all(a['unique']=='1' and a['contig']==v['contig'] and
                     a['strand']=='+' and a['near']==v[z] for a,z in zip(anchors,'ab'))
        for t in targets:
            hits=[tests[t,h] for h in keys]
            high=[[r for r in hs if 30<=int(r['mapq'])<255] for hs in hits]
            rivals=[sum(int(r['mapq'])<30 and int(r['matches'])*10>=9*int(r['span'])
                        for r in hs) for hs in hits]
            call,center=linked(high[0],high[1],profiles[t])
            match=center!='.'
            if match and ((center['strand']==v['strand'])!=(high[0][0]['strand']=='+')):
                call='BAD_ORIENTATION'
            placements.append([k,source,t,*map(len,hits),*map(len,high),*rivals,call,
                               *([center[c] for c in ('contig','tstart','tend')] if match else ['.']*3)])
            if t!=source:continue
            good=(baseline and call in ('LONG','SHORT') and center['contig']==v['contig'] and
                  center['tstart']==v['a'] and center['tend']==v['b'] and all(
                   hs[0]['strand']=='+' and hs[0]['tstart']==a['start'] and hs[0]['tend']==a['end']
                   and hs[0]['matches']==a['length'] for hs,a in zip(high,meta)))
            strict=good and not any(rivals)
            clean=strict and not any(int(a['competition']) for a in anchors)
            unique=clean and all(len(h)==1 for h in hits)
            report.append([k,source,v['state'],*repeat,*[len(overlap[h]) for h in keys],
                           *[a['length'] for a in meta],*[a['distance'] for a in meta],
                           *[a['competition'] for a in anchors],*rivals,
                           *map(int,(baseline,good,strict,clean,unique))])
    if len(report)!=len(origin):raise ValueError('missing host check')
    write(out/'hosts.tsv',('id source state L_lib R_lib L_shared R_shared L_length R_length L_dist R_dist '
          'L_comp R_comp L_rival R_rival baseline anchored reduced conservative exclusive').split(),report)
    write(out/'projected.tsv',('id source target L_hits R_hits L_unique R_unique L_rival R_rival '
          'state contig start end').split(),placements)
    print((out/'hosts.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

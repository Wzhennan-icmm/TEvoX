"""Check independent distal host words in the same alignment."""
from pathlib import Path
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_reads as tr
import tevox_mixture as mx

FOCUS=['F0014','F0019','F0022','F0023','F0024']
HEADER='id contig side start end positions'.split()


def outer_sites(root):
    sites=mx.intervals(root/'reads/targets.tsv')
    for k in FOCUS[1:]:
        c,a,b=sites[k]
        yield k,c,'L',a-2000,a-600
        yield k,c,'R',b+600,b+2000
    for r in tr.table(root/'pao/unmasked.tsv',['query']):
        if r['query'] in ('F0014L','F0014R'):
            yield 'F0014',r['contig'],r['query'][-1],int(r['start']),int(r['end'])


def live(root,ref):
    intervals=list(outer_sites(root))
    data={}
    counts={}
    for c,s in mx.genome(ref):
        for k,ct,side,x,y in intervals:
            if c!=ct:continue
            entries={}
            for i in range(x,y-mx.K+1):
                piece=s[i:i+mx.K]
                ck=mx.encode(piece)
                if ck is None:continue
                rk=mx.encode(piece.translate(mx.REV)[::-1])
                counts[ck]=counts[rk]=0
                entries[i]=(ck,rk)
            data[k,side]=entries
    for c,s in mx.genome(ref):mx.count_words(s,counts)
    result=[]
    for k,c,side,a,b in intervals:
        good=mx.ranges(i for i,(x,y) in data[k,side].items() if counts[x]+counts[y]==1)
        result.append([k,c,side,a,b,good])
    tr.write(root/'reads/distal.tsv',HEADER,result)


def key(r):
    return (r['query'],int(r.get('start',r.get('tstart'))),
            int(r.get('end',r.get('tend'))),r['strand'])


def links(root,dest,mappings=None,obs=None):
    data={}
    expected=set(outer_sites(root))
    for r in tr.table(root/'reads/distal.tsv',HEADER):
        k,c,side,x,y=r['id'],r['contig'],r['side'],int(r['start']),int(r['end'])
        expected.remove((k,c,side,x,y))
        data[k,side]=mx.unpack(r['positions'],x,y-mx.K)
    if expected:raise ValueError('missing outer anchors')
    if mappings is None:mappings=tr.table(root/'reads/map.tsv.gz',tr.ALIGN)
    if obs is None:obs=tr.table(dest/'main/observations.tsv',mx.OBS)
    records={key(r):r for r in mappings if r['primary']=='P'}
    out=[]
    for r in obs:
        k=r['id']
        if k not in FOCUS or r['evidence'] not in ('LONG','SHORT'):continue
        raw=records[key(r)]
        matches=set()
        t=int(raw['tstart'])
        for n,op in re.findall(r'([0-9]+)([=XDI])',raw['cigar']):
            n=int(n)
            if op=='=' and n>=mx.K:matches.update(range(t,t+n-mx.K+1))
            if op!='I':t+=n
        left,right=[mx.nonoverlap(matches,data[k,w]) for w in 'LR']
        out.append([k,r['query'],r['strand'],r['evidence'],r['decision'],left,right,
                    int(min(left,right)>=2)])
    tr.write(dest/'linked.tsv','id query strand evidence proximal left21 right21 both'.split(),out)


if __name__=='__main__':
    {'live':live,'replay':links}[sys.argv[1]](*map(Path,sys.argv[2:]))

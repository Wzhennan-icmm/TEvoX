"""Local check of the additional left-flank hits in droYak2, without base exports."""
from pathlib import Path
import sys

from host_extended import YAK
from host_live import GCF,rc,read,write,fasta_records,reference
from host_score import project

FOCUS=('F0023','F0024')


def extract(base,d):
    refs=reference(base,d)
    sources={r['id']:r for r in read(d/'sites.tsv')}
    paths={r['id']:r for r in read(d/'junctions.tsv') if r['assembly']==YAK}
    src=next(x.decode() for c,x in fasta_records(base/refs[GCF]['path']) if c=='NC_052530.2')
    rows=[]
    competitors=[]
    for r in read(d/'maps.tsv.gz'):
        k=r['query'][:5]
        if (r['assembly']==YAK and k in FOCUS and r['query']==k+'LA'
                and r['contig']!=paths[k]['contig'] and 999 in project(r)):
            competitors.append(r)
    for c,seq in fasta_records(base/refs[YAK]['path']):
        for r in competitors:
            if r['contig']!=c:continue
            k=r['query'][:5]
            a,b=int(sources[k]['left']),int(sources[k]['right'])
            x=project(r)[999][0]+1
            ref=src[a-1000:b+1000]
            if r['strand']=='+':y=seq[x-1000:x+3000].decode()
            else:y=rc(seq[-x-3000:-x+1000].decode())
            if len(y)!=4000:raise ValueError('incomplete competing path')
            codes=''.join('N' if q not in 'ACGT' else '=' if p==q else 'X'
                          for p,q in zip(ref,y))
            rows.append([k,c,r['strand'],abs(x),b-a,codes])
    write(d/'local.tsv.gz','id contig strand cut span observations'.split(),sorted(rows))


def score(src,out):
    rows=[]
    for r in read(src/'local.tsv.gz'):
        n=int(r['span'])
        v=r['observations']
        if len(v)!=2000+n or not set(v)<=set('=NX'):raise ValueError('invalid local comparison')
        cut=1000+n
        clear=next((i for i,t in enumerate(v[1000:]) if t=='N'),len(v)-1000)
        core=v[1000:cut]
        pair=int(v[999:1001]==v[cut-1:cut+1]=='==')
        rows.append([r['id'],r['contig'],r['strand'],r['cut'],clear,v[:1000].count('='),
                     n,core.count('='),core.count('N'),pair,v[cut:cut+48].count('=')])
    write(out/'competitors.tsv',('id contig strand cut clear_after_cut left1000 span '
          'matches ambiguous both_words right48').split(),rows)


if __name__=='__main__':
    {'extract':extract,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

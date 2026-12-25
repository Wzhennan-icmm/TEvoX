"""Post hoc agreement at two host differences noticed in the Illumina audit."""
from collections import Counter,defaultdict
from pathlib import Path
import gzip
import hashlib
import sys
from links import tr,mx,key
from host_score import read,write
from host_phase import contiguous
from batch_score import OLD,NEW
from retype import panel

POINTS={'F0023':-63,'F0024':-18}
FIELDS='id sample platform state read offset label'.split()


def live(root,ref,old,new,short):
    sites=mx.intervals(root/'reads/targets.tsv')
    native=next(seq for c,seq in mx.genome(ref) if c=='NC_052530.2')
    alts={}
    rows=[]
    with gzip.open(short,'rb') as f:fragments=dict(line.strip().split() for line in f)
    for r in read(root/'illumina/host_kept.tsv'):
        k=r['id']
        off=POINTS[k]
        start=151*(int(r['mate'])-1)
        seq=fragments[r['spot'].encode()][start:start+151]
        if r['strand']=='-':seq=seq.translate(mx.REV)[::-1]
        base=seq[off-int(r['offset'])]
        nuc=native[sites[k][1]+off]
        if r['state']=='short':
            if alts.setdefault(k,base)!=base or nuc==base:raise ValueError('non-uniform short marker')
        elif nuc!=base:raise ValueError('long marker differs')
        rows.append([k,OLD,'ILLUMINA','SHORT' if r['state']=='short' else 'LONG',r['spot'],off,
                     'REFERENCE' if nuc==base else 'ALTERNATIVE'])
    for sid,folder,raw in [(OLD,'bases',old),(NEW,'repeat_bases',new)]:
        data=panel(root,sid==NEW)
        hashes={r['query']:r['sha256'] for r in read(root/folder/'spots.tsv')}
        maps={}
        paths=[root/'reads/map.tsv.gz'] if sid==OLD else list((root/'batch').glob('SRR*/map.tsv.gz'))
        for path in paths:
            for r in tr.table(path,tr.ALIGN):
                if r['primary']!='P':continue
                if sid==NEW:r['query']=path.parent.name+'.'+r['query']
                maps[key(r)]=r
        for q,m in sorted(data.items()):
            k=m['id']
            if k not in POINTS or m['decision']!='KEEP':continue
            r=maps[key(m)]
            x=gzip.decompress((raw/(q+'.gz')).read_bytes())
            if hashlib.sha256(x).hexdigest()!=hashes[q]:raise ValueError('read changed')
            if r['strand']=='-':
                x=x.translate(mx.REV)[::-1]
                origin=len(x)-int(r['qend'])
            else:origin=int(r['qstart'])
            c,a,b=sites[k]
            pos=a+POINTS[k]
            hits=tr.project(r,a,b)
            value='.'
            if contiguous(hits,pos,1):
                called=x[origin+hits[pos][0]]
                value='REFERENCE' if called==native[pos] else 'ALTERNATIVE' if called==alts[k] else 'OTHER'
            rows.append([k,sid,'PACBIO',m['evidence'],q,POINTS[k],value])
    write(root/'bases/cross_input.tsv',FIELDS,rows)


def score(root,out):
    counts=defaultdict(Counter)
    for r in tr.table(root/'bases/cross_input.tsv',FIELDS):
        if int(r['offset'])!=POINTS[r['id']]:raise ValueError('changed marker position')
        counts[tuple(r[f] for f in FIELDS[:4])][r['label']]+=1
    write(out/'cross.tsv',FIELDS[:4]+['reference','alternative','other','missing'],
          ([*k,c['REFERENCE'],c['ALTERNATIVE'],c['OTHER'],c['.']] for k,c in sorted(counts.items())))


if __name__=='__main__':{'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

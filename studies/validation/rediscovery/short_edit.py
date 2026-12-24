"""Post-screen, seedless common-end edit comparison for the four short joined loci."""
from collections import defaultdict
import subprocess
import sys
import random
from pathlib import Path
from focus import read, write
from tevox_ultrashort import fasta, mo


def probes(d, geometry):
    loci = mo.alleles(d/'alleles.tsv')
    rng = random.Random(170521)
    for row in read(geometry):
        k = row['locus_id']
        if row['status']!='GEOMETRY_ONLY':
            continue
        a,b = (loci[k][g][2] for g in ('yakuba','erecta'))
        if min(len(a),len(b))<19 or max(len(a),len(b))>63:
            continue
        pos,extra = mo.align(a,b)
        parts = []
        for i in range(len(a)+1):
            parts.extend(('',b[j]) for j in extra.get(i,[]))
            if i<len(a):
                parts.append((a[i],b[pos[i]] if pos[i] is not None else ''))
        # Shuffle aligned pairs and gaps jointly in short contiguous blocks.
        blocks = [parts[i:i+3] for i in range(0,len(parts),3)]
        for j in range(20):
            if j:
                rng.shuffle(blocks)
            x,y = (''.join(pair[side] for block in blocks for pair in block) for side in (0,1))
            if not j and (x,y)!=(a,b):
                raise ValueError(k)
            yield k+'.'+str(j),x,y


def live(exe, d, geometry, lib, members, out):
    m = {r['reference']:r for r in read(members)}
    import tempfile
    with tempfile.TemporaryFile('w+') as f:
        for q,x,y in probes(d,geometry):
            print('Q',q,x,y,file=f)
        for name,seq in fasta(lib):
            print('R',name,seq,file=f)
        f.seek(0)
        groups = defaultdict(dict)
        with subprocess.Popen([exe],stdin=f,stdout=subprocess.PIPE,text=True) as p:
            for line in p.stdout:
                q,ref,end,z,a,b = line.split()
                info = m[ref]
                key = q,info['excluded']
                value = max(int(a),int(b)),ref,end,z,a,b
                family = info['family']
                if family not in groups[key] or value<groups[key][family]:
                    groups[key][family] = value
            if p.wait():
                raise RuntimeError('edit scan failed')
    rows = []
    for (q,v),group in sorted(groups.items()):
        for i,(fam,h) in enumerate(sorted(group.items(),key=lambda x:x[1])[:2]):
            rows.append((q,v,i+1,fam,*h))
    write(out/'nearest.tsv','query excluded rank family distance ref end strand yak ere'.split(),rows)


def score(src,out):
    groups = {(r['query'],r['excluded'],r['rank']):r for r in read(src/'nearest.tsv')}
    rows = []
    for k in sorted({q.split('.')[0] for q,_,_ in groups}):
        top,runner,veto = [groups[k+'.0',v,i] for v,i in [('0','1'),('0','2'),('1','1')]]
        better = sum(int(groups[k+'.'+str(i),'0','1']['distance'])<=int(top['distance']) for i in range(1,20))
        rows.append((k,top['family'],top['yak'],top['ere'],top['distance'],runner['distance'],
                     veto['distance'],better,19))
    write(out/'short.tsv','locus_id family yak ere max_ed next_family_ed veto_ed decoys_le draws'.split(),rows)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

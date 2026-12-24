"""Test the closest short match against full permutations of six aligned columns."""
from itertools import permutations
from pathlib import Path
import subprocess
import sys
import tempfile
from focus import read, write
from tevox_ultrashort import fasta, mo


def live(exe, genome, library, members, out):
    k = 'G003120'
    q = mo.alleles(genome/'alleles.tsv')[k]
    a,b = (q[g][2] for g in ('yakuba','erecta'))
    pos,extra = mo.align(a,b)
    cols = []
    for i in range(len(a)+1):
        cols.extend(('',b[j]) for j in extra.get(i,[]))
        if i<len(a):
            cols.append((a[i],b[pos[i]] if pos[i] is not None else ''))
    assert len(cols)==37
    include = {r['reference'] for r in read(members) if r['excluded']=='0'}
    with tempfile.TemporaryFile('w+') as f:
        for i,order in enumerate(permutations(range(6))):
            parts = [cols[6*j:6*j+6] for j in order]+[cols[36:]]
            x,y = (''.join(pair[side] for block in parts for pair in block) for side in (0,1))
            if i==0 and (a,b)!=(x,y):
                raise ValueError('misaligned bodies')
            print('Q',i,x,y,file=f)
        for ref,seq in fasta(library):
            if ref in include:
                print('R',ref,seq,file=f)
        f.seek(0)
        results = {}
        with subprocess.Popen([exe],stdin=f,stdout=subprocess.PIPE,text=True) as p:
            for line in p.stdout:
                i,ref,end,z,x,y = line.split()
                value = (max(int(x),int(y)),ref,end,z,x,y)
                if i not in results or value<results[i]:
                    results[i] = value
            if p.wait():
                raise RuntimeError('scan failed')
    write(out/'hexamer.tsv','order distance reference end strand yak ere'.split(),
          [(i,*results[str(i)]) for i in range(720)])


def score(data,out):
    rows = read(data/'hexamer.tsv')
    if [int(r['order']) for r in rows]!=list(range(720)):
        raise ValueError('incomplete permutations')
    observed = int(rows[0]['distance'])
    n = sum(int(r['distance'])<=observed for r in rows)
    write(out/'hexamer_result.tsv','locus_id observed_least_max_ed as_good draws fraction'.split(),
          [('G003120',observed,n,len(rows),round(n/len(rows),6))])


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

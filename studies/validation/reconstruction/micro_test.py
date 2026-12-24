"""Compare the indexed engine to all ungapped query/reference placements on toy inputs."""
import csv
from io import StringIO
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from micro import overlap


def rc(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def exhaustive(queries, references, veto):
    for name, sequence in references.items():
        n=len(sequence)
        for strand,ref in [('+',sequence),('-',rc(sequence))]:
            for query,q in queries.items():
                for x in range(len(q)-15):
                    for y in range(n-15):
                        for size in range(16,min(n-y,len(q)-x)+1):
                            target=ref[y:y+size]
                            if set(target)-set('ACGT'):
                                break
                            diff=sum(a!=b for a,b in zip(q[x:x+size],target))
                            if diff>1:
                                break
                            a=y if strand=='+' else n-y-size
                            yield (query,name,strand,str(int(name in veto)),str(x),str(a),
                                   str(a+size),str(diff),str(size-2*diff))


def test():
    dna='TTACGAGAGCGTGGTACCCAC'
    queries={'sample':dna, 'short':dna[:15], 'tail':'GGG'+dna[:16],
             'long':rc(dna), 'veto':rc(dna[:16])}
    refs={'exact':dna,'reverse':'TGA'+rc(dna)+'GG','gap':dna[:10]+'N'+dna[11:],
          'double':'CC'+dna[2:],'partial':dna[-16:]}
    for i,c in enumerate(dna):
        refs['at'+str(i)]=dna[:i]+('T' if c!='T' else 'A')+dna[i+1:]
    excluded={'exact','partial','at5'}
    expected=sorted(exhaustive(queries,refs,excluded))
    with TemporaryDirectory() as temp:
        d=Path(temp)
        (d/'veto').write_text('\n'.join(sorted(excluded))+'\n')
        (d/'lib').write_text(''.join('>'+k+'\n'+seq+'\n' for k,seq in refs.items()))
        inp=''.join(q+' 1 '+seq+'\n' for q,seq in queries.items())
        subprocess.run(['c++','-std=c++17','-O2',Path(__file__).with_name('micro.cpp'),'-o',d/'engine'],check=True)
        result=subprocess.run([d/'engine',d/'lib',d/'veto',d/'log'],input=inp,text=True,
                              stdout=subprocess.PIPE,check=True)
        with (d/'log').open() as f:
            hits=csv.reader(f,delimiter='\t')
            next(hits)
            observed=sorted(map(tuple,hits))
        if observed!=expected:
            raise ValueError('indexed search differs from exhaustive enumeration')
        for r in csv.DictReader(StringIO(result.stdout),delimiter='\t'):
            for label,flag in [('best','0'),('excluded_best','1')]:
                value=max((int(h[-1]) for h in expected if h[0]==r['query'] and h[3]==flag),default=0)
                if value!=int(r[label]):
                    raise ValueError('maximum does not match')
    a=dict(reference='a',strand='+',start=7,end=23)
    assert overlap(a,dict(a,start=11)) and not overlap(a,dict(a,start=12))
    assert not overlap(a,dict(a,strand='-')) and not overlap(a,dict(a,reference='b'))
    print(len(expected),'exhaustive segment records agree, including reverse and excluded cases')


if __name__=='__main__':
    test()

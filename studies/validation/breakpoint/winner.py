"""Post-hoc sensitivity of the interruption tail to reselecting local hits."""
import sys
import subprocess
from collections import Counter
from pathlib import Path
from interruptions import profiles, mo, fasta, table, write, measure, evaluate, unanimous

DRAWS = 9999
FOCUS = {'G006043':('genome','a17/genome',1,1811),'R001713':('trim','a16/trim',3,80)}


def live(base,panels,scanner,out):
    lib = base/'a15/mosaic/raw3'
    excluded = set((lib/'exclude.txt').read_text().splitlines())
    lines = [f'F {k} {s}' for k,s in fasta(lib/'library.fa') if k not in excluded]
    obs = {r['locus_id']:r for r in table(out/'interruptions.tsv') if r['panel'] in ('trim','genome')}
    scores = {}
    for key,(panel,folder,k,n) in FOCUS.items():
        raw = {r['locus_id']:r for r in table(panels/panel/'features.tsv')}
        scores[key] = int(raw[key]['score'])
        data = mo.alleles(base/folder/'alleles.tsv')[key]
        cols,w = profiles(data,False)
        carrier = ''.join(map(unanimous,cols))
        weights = ' '.join(str(i) for c in w for i in c)
        lines.append(f'Q {key} {k} {DRAWS} {180776+k} {carrier} {weights}')
    output = subprocess.check_output([scanner],input='\n'.join(lines)+'\n',text=True)
    hist = Counter()
    counts = Counter()
    for line in output.splitlines():
        key,i,value,ref,carrier = line.split()
        if int(i)!=counts[key]:
            raise ValueError('invalid scan order')
        counts[key]+=1
        tail,priority = ('.',0) if ref=='.' else evaluate(len(ref),*measure(ref,carrier))
        if i=='0':
            if not priority or tail!=obs[key]['tail'] or scores[key]!=int(value):
                raise ValueError('changed winner')
        else:
            hist[key,tail if priority else '.']+=1
    if set(counts)!=set(FOCUS) or any(n!=DRAWS+1 for n in counts.values()):
        raise ValueError('missing draws')
    write(out/'histogram.tsv',['locus_id','priority_tail','n'],
          [[key,x,n] for (key,x),n in sorted(hist.items())])
    score(out,out)


def score(src,out):
    obs = {r['locus_id']:r for r in table(out/'interruptions.tsv') if r['panel'] in ('trim','genome')}
    hist = list(table(src/'histogram.tsv'))
    result = []
    for key,(panel,_,k,n) in FOCUS.items():
        if obs[key]['priority']!='1' or int(obs[key]['lag'])!=k:
            raise ValueError('diagnostic changed')
        p = float(obs[key]['tail'])
        rows = [r for r in hist if r['locus_id']==key]
        if sum(int(r['n']) for r in rows)!=DRAWS:
            raise ValueError('incomplete histogram')
        ge = sum(int(r['n']) for r in rows if r['priority_tail']!='.' and float(r['priority_tail'])<=p)
        corrected = (1+ge)/(DRAWS+1)
        result.append([panel,key,k,p,DRAWS,ge,corrected,min(1.,corrected*n)])
    write(out/'selection.tsv','panel locus_id lag local_tail draws ge reselected panel_scaled'.split(),result)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

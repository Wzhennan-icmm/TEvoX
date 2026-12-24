"""Fixed paired challenges for the structural repeat-family screen."""
from collections import Counter, defaultdict
import csv
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_nonauto as na

CASES = ('intact','eroded','shifted','tail','no_duplication','periodic','shared_flank',
         'one_block','host','excluded')


def simulate(seed=210391):
    rng=random.Random(seed)
    def dna(n):
        return ''.join(rng.choices('ACGT',k=n))
    def mutate(seq,rate):
        return ''.join(rng.choice('ACGT'.replace(c,'')) if rng.random()<rate else c for c in seq)
    extra = () if seed==210391 else ('random_ends','random_core')
    for founder in range(30):
        terminal=dna(10)
        core=dna(rng.randint(64,132))
        motif=dna(6)
        left,right=dna(120),dna(120)
        # The two extra conditions share founders within the new stream.
        for case in CASES+extra:
            other=dna(10) if case=='random_ends' else None
            k='%s.%02d'%(case,founder)
            for i in range(8):
                a,b=(left,right) if case=='shared_flank' else (dna(120),dna(120))
                t=terminal+core+na.rc(terminal)
                if case=='random_ends':
                    t=terminal+core+other
                if case=='random_core':
                    t=terminal+dna(len(core))+na.rc(terminal)
                if case=='tail':
                    t=dna(2)+t[2:-10]+'A'*10
                if case=='periodic':
                    t=terminal+motif*22+na.rc(terminal)
                t=mutate(t,.105 if case=='eroded' else .025)
                w=3+founder%6
                if case!='no_duplication':
                    b=a[-w:]+b[w:]
                if case=='shifted':
                    t=mutate(terminal+core+na.rc(terminal),.02)
                    off=1+founder%2
                    a,t,b=dna(off)+a[:-off],a[-off:]+t[:-off],t[-off:]+b[:-off]
                x=80000*(i+1)
                yield [k,'s'+str(i),'asm','ctg'+str(founder),x,x+len(t),'+',
                       'carrier' if i<2 else 'copy',a,t,b,
                       'repeat' if case=='one_block' and i>=2 else str(i),'.',
                       int(case=='host'),int(case=='excluded'),0]


def verify(out,seed=210391):
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'panel.tsv'
        na.write(path,na.PANEL,simulate(seed))
        na.measure(path,out)
    na.replay(out/'features.tsv.gz',out)
    stats=defaultdict(Counter)
    for r in na.read(out/'pooled.tsv',na.SUMMARY):
        stats[r['locus_id'].split('.')[0]]['pooled']+=r['disposition'].endswith('_REVIEW')
    for r in na.read(out/'summary.tsv',na.SUMMARY):
        key=r['locus_id'].split('.')[0]
        st=stats[key]
        st['total']+=1
        st['enough']+=int(r['eligible'])>=3
        st['architecture']+=r['architecture']!='.'
        st['review']+=r['disposition'].endswith('_REVIEW')
        st['expected']+=r['disposition']==('TAIL_REVIEW' if key=='tail' else 'INVERTED_REVIEW')
    head='case total enough architecture review expected pooled'.split()
    na.write(out/'metrics.tsv',head,([k,*(stats[k][c] for c in head[1:])] for k in sorted(stats)))


if __name__=='__main__':
    folder=Path(sys.argv[1])
    folder.mkdir(parents=True)
    verify(folder,int(sys.argv[2]) if len(sys.argv)>2 else 210391)
    print((folder/'metrics.tsv').read_text())

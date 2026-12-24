"""Post hoc symmetric arm ties, assessed separately from frozen outputs."""
from collections import Counter
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import graph_sim as sim
import tevox_graph as tg

STATS = 'dataset rows peak_changes local_changes decision_changes cut_changes reverse_conflicts_old reverse_conflicts_new'.split()
EVIDENCE = ('dataset locus_id sample mode old_left old_right new_left new_right offset old_local '
            'new_local old_decision new_decision old_cut new_cut old_reverse new_reverse').split()


def score(rows,out):
    counts = {}
    for r in rows:
        a = counts.setdefault(r['dataset'],Counter())
        a['rows']+=1
        a['peak_changes']+=any(r['old_'+k]!=r['new_'+k] for k in ('left','right'))
        for k in ('local','decision','cut'):
            a[k+'_changes']+=r['old_'+k]!=r['new_'+k]
        for mode in ('old','new'):
            a['reverse_conflicts_'+mode]+=r[mode+'_reverse']!=r[mode+'_local']
    if {k:c['rows'] for k,c in counts.items()}!=dict(panel=609,h2=504,h3=348,initial=2430,blind=2430):
        raise ValueError('incomplete comparison')
    out.mkdir(parents=True,exist_ok=True)
    tg.write(out/'agreement.tsv',STATS,([k,*(v[f] for f in STATS[1:])] for k,v in sorted(counts.items())))
    print((out/'agreement.tsv').read_text())


def run(base,output):
    rows = []
    with TemporaryDirectory(dir=output.parent) as tmp:
        tmp = Path(tmp)
        for dataset in ('panel','h2','h3',*sim.SEEDS):
            if dataset in sim.SEEDS:
                w,a,_ = sim.panel(sim.SEEDS[dataset])
                w = [dict(zip(tg.WINDOWS,r)) for r in w]
            else:
                w = sim.read(base/dataset/'windows.tsv')
                a = [list(r.values()) for r in sim.read(base/dataset/'anchors.tsv')]
            groups = []
            for rev in (False,True):
                if rev:
                    for r in w:
                        r['sequence']=r['sequence'].translate(tg.COMP)[::-1]
                        r['strand']='+' if r['strand']=='-' else '-'
                        r['center']=len(r['sequence'])-int(r['center'])
                tg.write(tmp/'w',tg.WINDOWS,([r[k] for k in tg.WINDOWS] for r in w))
                tg.write(tmp/'a',tg.ANCHORS,[] if rev else a)
                for legacy in (True,False):
                    with TemporaryDirectory(dir=tmp) as sub:
                        result=Path(sub)/'out'
                        tg.run(tmp/'w',tmp/'a',result,first_tie=legacy)
                        groups.append(sim.read(result/'sample.tsv'))
            for old,new,x,y in zip(*groups):
                key=[old[k] for k in ('locus_id','sample','mode')]
                if any([r[k] for k in ('locus_id','sample','mode')]!=key for r in (new,x,y)):
                    raise ValueError('order mismatch')
                rows.append([dataset,*key,old['left_peak'],old['right_peak'],new['left_peak'],new['right_peak'],
                             old['offset'],old['local'],new['local'],old['decision'],new['decision'],old['cut'],
                             new['cut'],x['local'],y['local']])
    output.mkdir()
    tg.write(output/'pairs.tsv',EVIDENCE,rows)
    replay(output,output)


def replay(src,out):
    score(tg.read(src/'pairs.tsv',EVIDENCE),out)


if __name__=='__main__':
    {'measure':run,'replay':replay}[sys.argv[1]](*map(Path,sys.argv[2:]))

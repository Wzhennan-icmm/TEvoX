"""Conditional intron histories on two explicit species backbones. Never fit a TE tree."""
from collections import defaultdict
from pathlib import Path
import sys
from protein import read,write

CARRIERS = ('erecta', ('teissieri', ('yakuba', 'santomea')))
MEL = ('melanogaster', ('simulans','sechellia'))
PARENT = (CARRIERS,MEL)
SUZ = ('biarmipes','suzukii')
ELE = ('elegans','rhopaloa')
OUTER = ('pseudoobscura','willistoni','virilis')
NEAR = (PARENT, SUZ, 'takahashii', 'eugracilis', 'ficusphila', ELE, 'kikkawai')
TREES = {
    'polytomy': (NEAR,'ananassae',*OUTER),
    'nested': ('virilis',('willistoni',('pseudoobscura',('ananassae',
               ('kikkawai',(ELE,('ficusphila',('eugracilis',((SUZ,'takahashii'),PARENT)))))))))
}


def leaves(tree):
    if isinstance(tree,str):
        yield tree
    else:
        for node in tree:
            yield from leaves(node)


def costs(tree, states, gain, loss, fixed):
    """Sankoff costs for state 0 and 1, allowing either at an unknown leaf."""
    if isinstance(tree,str):
        return [0 if states.get(tree,i)==i else float('inf') for i in (0,1)]
    result = [0,0]
    for child in tree:
        absent,present = costs(child,states,gain,loss,fixed)
        result[0] += min(absent,present+gain)
        result[1] += min(absent+loss,present)
    if tree in fixed:
        result[1-fixed[tree]]=float('inf')
    return result


def compare(tree, states, gain, loss):
    return [min(costs(tree,states,gain,loss,{PARENT:p,CARRIERS:1})) for p in (0,1)]


def run(folder,splice,out):
    out.mkdir(exist_ok=True)
    models=defaultdict(dict)
    for r in read(folder/'positions.tsv'):
        if r['state'] in ('INTRON','CONTINUOUS'):
            models[r['locus_id']][r['species']] = int(r['state']=='INTRON')
    checks = [('full',()),('omit_distant',OUTER),('omit_suzukii_group',SUZ),('omit_elegans_group',ELE)]
    checks += [('drop_'+t,(t,)) for t in sorted(set(leaves(TREES['polytomy']))-set(leaves(CARRIERS)))]
    rna={(r['locus_id'],r['species']) for r in read(splice/'rna.tsv') if r['status']=='RNA_SUMMARY'}
    records=[]
    for locus,states in sorted(models.items()):
        # All eight discovery sites had a continuous annotated dm6 exon.
        states['melanogaster']=0
        missing=[t for t,v in states.items() if v==1 and (locus,t) not in rna]
        for panel,drop in checks+[('rna_introns',missing)]:
            subset = {t:s for t,s in states.items() if t not in drop}
            for name,tree in TREES.items():
                if not set(subset)<=set(leaves(tree)):
                    raise ValueError('unrecognized taxon')
                for g,l in ((1,1),(2,1),(1,2)):
                    new,old=compare(tree,subset,g,l)
                    verdict='RETAINED' if old<new else 'GAIN' if new<old else 'TIE'
                    records.append((locus,panel,name,g,l,sum(subset.values()),len(subset)-sum(subset.values()),
                                    new,old,verdict))
    write(out/'histories.tsv','locus_id panel tree gain_cost loss_cost intron continuous gained retained lower_cost',records)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

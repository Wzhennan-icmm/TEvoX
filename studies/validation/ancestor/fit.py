"""Refit append-only ancestor calls on the pre-existing insertion/deletion panels."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from multihop.fit import fit, read, key, joint, multi


def compare(base, output):
    changes, counts = [], []
    arms = {name:[] for name in ('alpha13','terminal','both','restricted')}
    for stage, extension, species in [('stage1','middle',('ficusphila','takahashii')),
                                      ('stage2','real',('droAna2','elegans'))]:
        before = base/'chain'/stage
        result = base/extension
        prior = {key(r):r for r in read(before/'calls.tsv')}
        fresh = {key(r):r for r in read(result/'calls.tsv')}
        union = {key(r):r for r in read(result/'combined.tsv')}
        if prior.keys() & fresh.keys() or prior.keys() | fresh.keys()!=union.keys():
            raise ValueError('inconsistent append-only comparison')
        for dest in arms.values():
            dest.extend(prior.values())
        arms['both'].extend(fresh.values())
        if stage=='stage2':
            arms['terminal'].extend(fresh.values())
        old_four = {key(r) for r in read(before/'return/audit.tsv') if r['four']=='SUPPORTED'}
        new_four = {key(r) for r in read(result/'return/audit.tsv') if r['four']=='SUPPORTED'}
        strict_new = set()
        for k,r in sorted(fresh.items()):
            n = len(multi.names(r['observed']))
            if n>=2 and k in new_four:
                arms['restricted'].append(r)
                strict_new.add(k)
            changes.append((*k,r['state'],r['node'],n,int(k in new_four),
                            int(k in strict_new),r['depth'],r['intermediates']))
        for g in species:
            prev = {k for k in prior if k[1]==g}
            add = {k for k in fresh if k[1]==g}
            counts.append((g,len(prev),len(add),len(prev)+len(add),
                sum(fresh[k]['state']=='J' for k in add),
                sum(len(multi.names(fresh[k]['observed']))>=2 for k in add),
                len(prev & old_four),len(add & new_four),len(add & strict_new),
                sum(fresh[k]['depth']=='3' for k in add)))
    seeds = read(base/'inputs/seed.tsv')
    fit(base,output,[(name,seeds,rows) for name,rows in arms.items()],
        ('all','strict','far','far_strict'))
    joint.write(output/'mapping.tsv',
        'target previous added total added_joined multiple_observed previous_four added_four added_restricted added_depth3'.split(),counts)
    joint.write(output/'changes.tsv',
        'locus_id target state node observed four restricted depth intermediates'.split(),changes)


if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))

"""Cross the two independent screens. A repeat family is only a review criterion."""
from collections import Counter, defaultdict
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_bridge as br
from tevox_bridge_check import write
from tevox_multihop import names


def decisions(states,groups,family):
    blank = {g for g,state in states.items() if state=='J'}
    long = {g for g,state in states.items() if state=='F'}
    sets = {groups[g] for g in blank}
    if long:
        status = 'OPPOSED' if blank else 'LONG_OUTSIDE'
    elif len(sets)<2:
        status = 'ONE_GROUP' if sets else 'UNRESOLVED'
    elif family!='REPEAT_REVIEW':
        status = 'UNTYPED'
    else:
        status = 'REVIEW'
    return br.joined(blank), br.joined(long), len(sets), status


def run(v,out):
    out.mkdir()
    samples = {r['genome_id']:r['group_id'] for r in br.rows(v/'inputs/groups.tsv',('genome_id','group_id'))}
    original = {r['locus_id']:r for r in br.rows(v/'indels/outgroups.tsv',
                ('locus_id','verified_J','verified_F','prior','relatives_F'))}
    family = {r['locus_id']:r for r in br.rows(v/'denovo/gaps/families.tsv',
              ('locus_id','status','group','dispersed1','dispersed2'))}
    if original.keys()!=family.keys():
        raise ValueError('family screen must include every primary allele')
    records = defaultdict(dict)
    for k,r in original.items():
        for state in 'JF':
            for g in names(r['verified_'+state]):
                if g in records[k]:
                    raise ValueError('contradictory original placement')
                records[k][g]=state
    overview = []
    for mode in ('baseline','long','alternate'):
        if mode!='baseline':
            for row in br.rows(v/mode/'calls.tsv',('locus_id','genome_id','state')):
                k,g = row['locus_id'],row['genome_id']
                if k not in original:
                    if mode=='alternate' and not k.startswith('U'):
                        continue
                    raise ValueError('missing long allele')
                if g in records[k] and records[k][g]!=row['state']:
                    raise ValueError('alternate assembly disagrees with primary state')
                records[k][g]=row['state']
        lines=[]
        for k,r in sorted(original.items()):
            f=family[k]
            lines.append((k,r['prior'],r['relatives_F'],f['status'],f['group'],f['dispersed1'],
                          f['dispersed2'],*decisions(records[k],samples,f['status'])))
        write(out/(mode+'.tsv'),'locus_id historical relatives_F repeat_status repeat_group dispersed_Y dispersed_E joined retained joined_groups decision',lines)
        totals=Counter(x[-1] for x in lines)
        overview.append((mode,len(lines),sum(x[7]!='.' for x in lines),sum(x[9]>=2 for x in lines),
                         *(totals[t] for t in ['LONG_OUTSIDE','OPPOSED','ONE_GROUP','UNRESOLVED','UNTYPED','REVIEW'])))
    write(out/'summary.tsv','mode total with_J multiple_J_groups retained_only conflict one_group missing untyped review',overview)
    print(*overview,sep='\n')


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

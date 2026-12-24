"""Re-evaluate fixed panels. No new species or duplicate assembly can vote twice."""
from collections import Counter, defaultdict
from pathlib import Path
from shutil import copyfile
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from multihop.fit import fit, read, key, joint, multi
from tevox_bridge import joined
from tevox_multihop import names


HERE = Path(__file__).resolve().parent
CLADE = 'droEre1,droYak2'
SPECIES = ['yakGCA','yakGCF','ereGCA','ereGCF','santomea','teissieri','orena']


def by_locus(path):
    rows = read(path)
    d = {r['locus_id']:r for r in rows}
    if len(d)!=len(rows):
        raise ValueError('repeated locus in '+str(path))
    return d


def get_positions(base):
    base_calls = read(base/'real/combined.tsv')
    old = [r for r in base_calls if r['genome_id']=='elegans']
    ana = [r for r in base_calls if r['genome_id']=='droAna2']
    primary = read(base/'canonical/combined.tsv')
    calls = read(base/'new/combined.tsv')
    verified = by_locus(base/'concordance/concordance.tsv')
    expected = {r['locus_id']:r for r in primary}
    check = {r['locus_id']:r for r in calls if r['genome_id']=='elegans2'}
    if verified.keys() != expected.keys() | check.keys():
        raise ValueError('inconsistent assembly index')
    for lid,r in verified.items():
        a,b=[tab.get(lid,{}).get('state','?') for tab in (expected,check)]
        if ((a,b)!=(r['left_state'],r['right_state']) or
                (r['decision']=='VERIFY' and (a!=b or r['forward']!='MATCH' or r['reverse']!='MATCH'))):
            raise ValueError('inconsistent concordance at '+lid)
    corroborated = [r for r in primary if verified[r['locus_id']]['decision']=='VERIFY']
    if any(r['genome_id']!='elegans' for r in primary):
        raise ValueError('wrong canonical target')
    if primary != read(base/'alternate/combined.tsv'):
        raise ValueError('automatic and manual component experiments disagree')
    if not {key(r) for r in old} <= {key(r) for r in primary}:
        raise ValueError('original target placements lost')
    for row in old:
        if any(row[f]!=expected[row['locus_id']][f] for f in ('contig','start','end','strand','state')):
            raise ValueError('inconsistent original coordinates')
    return old,ana,primary,calls,corroborated


def profile(base,out,data):
    old,ana,primary,calls,corroborated = data
    e2 = [r for r in calls if r['genome_id']=='elegans2']
    arms = [('alpha14',old),('canonical',primary),('replicate',e2),('verified',corroborated)]
    arms += [(t,[r for r in calls if r['genome_id']==t]) for t in ['rhopaloa','kikkawai']]
    lines = []
    for arm,rows in arms:
        for panel,n in [('S',1733),('G',17),('U',270)]:
            subset=[r for r in rows if r['locus_id'].startswith(panel)]
            if len(set(map(key,subset)))!=len(subset):
                raise ValueError('duplicate placement')
            states=Counter(r['state'] for r in subset)
            lines.append((arm,panel,n,len(subset),states['J'],states['F'],
                          sum(r['intermediates']!='.' for r in subset)))
    joint.write(out/'placement.tsv','arm panel input accepted J F dependent'.split(),lines)
    found = {r['locus_id'] for r in old}
    ids = by_locus(base/'concordance/concordance.tsv')
    support = []
    for tag,rows in [('original',old),('restored',[r for r in primary if r['locus_id'].startswith('S')
                       and r['locus_id'] not in found]),('long',[r for r in primary if r['locus_id'].startswith('U')])]:
        for state in 'JF':
            subset = [r for r in rows if r['state']==state]
            c = Counter(ids[r['locus_id']]['decision'] for r in subset)
            support.append((tag,state,len(subset),*(c[k] for k in
                            ['VERIFY','LEFT_ONLY','STATE_CONFLICT','DISCORDANT','UNRESOLVED'])))
    joint.write(out/'replication.tsv','cohort state n verified not_recalled state_conflict discordant unresolved'.split(),support)


def tree_fits(base,out,data):
    old,ana,primary,calls,corroborated = data
    middle=read(base/'middle/combined.tsv')
    more=[r for r in calls if r['genome_id']!='elegans2']
    seed=read(base/'inputs/seed.tsv')
    def arm(label,e):
        return (label,seed,[r for r in middle+ana+e if r['locus_id'].startswith('S')])
    arms=[arm('baseline',old),arm('canonical',primary),arm('verified',corroborated)]
    panels=('strict','far_strict')
    fit(base,out/'trees',arms,panels)
    scores=read(out/'trees/scores.tsv')
    extended=arm('expanded',corroborated+more)
    for variant in ['separate','pooled']:
        dest=out/variant
        inp=dest/'inputs'
        inp.mkdir(parents=True)
        for name in ['short.tsv','strict.txt','strict_drops.tsv']:
            copyfile(base/'inputs'/name,inp/name)
        groups=[r for r in read(HERE/'groups.tsv') if r['genome_id']!='elegans2']
        if variant=='pooled':
            for r in groups:
                if r['genome_id']=='rhopaloa':
                    r['group_id']='elegans'
        multi.save(inp/'groups.tsv',['genome_id','group_id'],groups)
        fit(dest,dest/'trees',[extended],panels)
        scores.extend(dict(r,method=variant) for r in read(dest/'trees/scores.tsv'))
    multi.save(out/'scores.tsv',list(scores[0]),scores)
    orig=by_locus(base/'trees/both_strict/fit/loci.tsv')
    derived=by_locus(out/'trees/baseline_strict/fit/loci.tsv')
    if orig!=derived:
        raise ValueError('baseline fit differs from previous panel')
    new=by_locus(out/'separate/trees/expanded_strict/fit/loci.tsv')
    retained=by_locus(out/'pooled/trees/expanded_strict/fit/loci.tsv')
    checks=defaultdict(dict)
    for r in read(base/'carriers/return/calls.tsv'):
        checks[r['locus_id']][r['genome_id']]=r['state']
    source=defaultdict(dict)
    for r in read(base/'carriers/markers.tsv'):
        if r['mask']=='.':
            source[r['locus_id']][r['genome_id']]=int(r['end'])-int(r['start'])
    lines=[]
    for k,r in sorted(orig.items()):
        if r['unique_clade']!=CLADE:
            continue
        if any(source[k][g] for g in ('droYak2','droEre1')):
            raise ValueError('original marker is not a shared short allele')
        def outcome(table):
            return 'SUPPORT' if table[k]['unique_clade']==CLADE else table[k]['status']
        lines.append((k,r['block_id'],source[k].get('dm6','.'),r['one_groups'],new[k]['one_groups'],
                      new[k]['zero_groups'],outcome(new),outcome(retained),
                      *(checks[k].get(g,'?') for g in SPECIES)))
    joint.write(out/'blocks.tsv','locus_id block dm6_bp old_F expanded_F expanded_J separate pooled'.split()+SPECIES,lines)
    stats=[]
    for g in SPECIES:
        for panel,n in [('S',17),('U',270)]:
            c=Counter(m[g] for k,m in checks.items() if k.startswith(panel) and g in m)
            stats.append((g,panel,n,c['J'],c['F'],n-c['J']-c['F']))
    joint.write(out/'carriers.tsv','genome panel input J F missing'.split(),stats)


def classify(observations,groups):
    # Every observed long form is a veto. Never count an assembly twice.
    short={groups[g] for g,s in observations.items() if s=='J'}
    long={groups[g] for g,s in observations.items() if s=='F'}
    if long:
        result = 'CONFLICT' if short else 'LONG_OUTSIDE'
    elif len(short)<2:
        result = 'ONE_GROUP' if short else 'UNRESOLVED'
    else:
        result = 'MULTI_JOIN'
    return short,long,result


def long_alleles(base,out,data):
    _,_,primary,calls,corroborated = data
    original=by_locus(base/'evidence/long.tsv')
    groups={r['genome_id']:r['group_id'] for r in read(HERE/'groups.tsv')}
    combined=dict(groups,rhopaloa='elegans')
    novel=[r for r in calls if r['genome_id']!='elegans2']
    subset=[r for r in calls if r['genome_id']=='elegans2']
    rows=[]
    for mode,extra in [('baseline',[]),('canonical',primary),('verified',corroborated),
                       ('expanded',corroborated+novel),('inclusive',primary+subset+novel)]:
        obs={k:{g:state for state,name in (('J','joined'),('F','retained')) for g in names(r[name])}
             for k,r in original.items()}
        for r in extra:
            k,g=key(r)
            if not k.startswith('U'):
                continue
            if r['intermediates']!='.':
                raise ValueError('dependent U placement needs review')
            if g in obs[k] and obs[k][g]!=r['state']:
                raise ValueError('inconsistent duplicate placement')
            obs[k][g]=r['state']
        for k,states in sorted(obs.items()):
            short,long,result=classify(states,groups)
            pooled,_,alt=classify(states,combined)
            rows.append((mode,k,*(joined(g for g,s in states.items() if s==state) for state in 'JF'),
                         len(short),len(long),len(pooled),result,alt,original[k]['repeat_status']))
    joint.write(out/'direction.tsv',
                'mode locus_id joined retained J_groups F_groups pooled_J decision pooled_decision repeat_status'.split(),rows)


def run(base,out):
    out.mkdir()
    data=get_positions(base)
    profile(base,out,data)
    tree_fits(base,out,data)
    long_alleles(base,out,data)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

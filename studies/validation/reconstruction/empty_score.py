"""Keep previous and independently recovered calls apart, and score held-out templates."""
from collections import Counter,defaultdict
from pathlib import Path
from statistics import median
import sys
from empty_map import INNER,OUTER,PLUS,read,write
from empty import joined,positions,passes

P10='U000885'
PRIOR='locus_id target contig start end strand state alternate forward reciprocal ancestor'.split()
DETAIL=('locus_id target group prior prior_alt previous_veto state rank relation decision '
        'contig start end strand residue weak_sources high_sources return_sources').split()


def key(r):
    return r['locus_id'],r['genome_id']


def compile_prior(root,d):
    rows={key(r):r for path in ('indels/reciprocal/calls.tsv','long/calls.tsv')
          for r in read(root/path) if r['genome_id'] in OUTER}
    extra={key(r):r for r in read(root/'alternate/calls.tsv') if r['locus_id'].startswith('U')}
    fwd={key(r):r['reason'] for r in read(root/'indels/forward/audit.tsv')}
    rcp={key(r):r['result'] for r in read(root/'indels/reciprocal/loci.tsv')}
    anc={key(r):r['decision'] for r in read(root/'long/audit.tsv')}
    for k,r in extra.items():
        if r['state']!='F' or k in rows:
            raise ValueError('unexpected earlier alternate')
    prev=[]
    for k in sorted(positions(d)):
        for g in OUTER:
            t=k,g
            r=rows.get(t,extra.get(t,{}))
            prev.append((*t,*(r.get(z,'.') for z in PRIOR[2:7]),int(t in extra),
                         fwd.get(t,'.'),rcp.get(t,'.'),anc.get(t,'.')))
    write(d/'previous.tsv',PRIOR,prev)


def agree(a,b):
    return all(a[k]==b[k] for k in ('state','contig','strand')) and all(
        abs(int(a[k])-int(b[k]))<=5 for k in ('start','end'))


def holdout(tmpl,calls,out):
    details=[]
    totals=defaultdict(Counter)
    for r in calls:
        k,g=r['locus_id'],r['target']
        if g not in INNER:
            continue
        t=tmpl[k][g].copy()
        t['state']='F' if int(t['end'])>int(t['start']) else 'J'
        signal=r['state']!='?'
        result='UNKNOWN'
        if signal:
            if r['state']!=t['state']:
                result='STATE_ERROR'
            elif any(r[z]!=t[z] for z in ('strand','contig')):
                result='PLACE_ERROR'
            elif not agree(r,t):
                result='CUT_ERROR'
            else:
                result='OK'
        details.append((k,g,t['state'],r['state'],r['reason'],result,
                        *(abs(int(r[z])-int(t[z])) if signal else '.' for z in ('start','end'))))
        if k==P10:
            continue
        for tier in ('strict','including_review'):
            c=totals[(tier,t['state'])]
            c['total']+=1
            if not signal or (tier=='strict' and r['rank']!='SUPPORTED'):
                continue
            c['called']+=1
            c[result]+=1
            c['exact']+=int(result=='OK' and all(t[z]==r[z] for z in ('start','end')))
    write(out/'heldout.tsv','locus_id target truth observed reason result left_error right_error'.split(),details)
    f='total called OK exact STATE_ERROR PLACE_ERROR CUT_ERROR'.split()
    write(out/'control.tsv',['tier','truth']+f,[(a,b,*(totals[a,b][z] for z in f)) for a,b in sorted(totals)])


def prior_veto(p):
    return (p['forward'] in {'COMPETITOR','CONFLICT','DISPLACED','DISTAL_CONFLICT','DUPLICATE_PRIMARY'}
            or p['reciprocal']=='CONFLICT' or p['ancestor'] in {'COMPETITOR','PRIOR_VETO','RETURN_CONFLICT'})


def reconcile(r,p):
    if r['state']=='?':
        return '.',('DISTAL_CONFLICT' if r['reason']=='CONFLICT' else r['reason'])
    if p['state']!='.':
        return ('AGREE','REPLICATE') if agree(r,p) else ('DISAGREE','CONFLICT')
    if prior_veto(p):
        return 'NEW','VETO'
    if r['rank']=='SUPPORTED':
        return 'NEW','HIGH'
    return 'NEW','CLUE'


def names(field):
    return set() if field=='.' else set(field.split(','))


def evaluate(mode,records):
    js,fs=set(),set()
    added=set()
    conflict=False
    for t in records:
        sp=t['target']
        if t['prior']!='.' and (mode!='baseline' or t['prior_alt']=='0'):
            (js if t['prior']=='J' else fs).add(sp)
        if mode in ('baseline','prior_alt'):
            continue
        if t['decision']=='CONFLICT' and (t['rank']=='SUPPORTED' or mode=='including_review'):
            conflict=True
        if t['decision']=='HIGH' or (mode=='including_review' and t['decision']=='CLUE'):
            (js if t['state']=='J' else fs).add(sp)
            if t['state']=='J':
                added.add(sp)
    groups={r['group'] for r in records if r['target'] in js}
    status=('CONFLICT' if conflict else 'OPPOSED' if js and fs else 'LONG' if fs else
            'MULTIPLE' if len(groups)>=2 else 'ONE' if js else 'UNKNOWN')
    return joined(js),joined(fs),joined(groups),len(groups),joined(added),status


def check_assemblies(details,extra,out):
    rows=[]
    for k in sorted(details):
        a=next(r for r in details[k] if r['target']=='elegans')
        b=next(r for r in extra[k] if r['target']=='elegans2')
        high=a['rank']==b['rank']=='SUPPORTED'
        outcome=('UNKNOWN' if '?' in (a['state'],b['state']) else
                 'MATCH' if a['state']==b['state'] else 'DISCORDANT')
        rows.append((k,a['state'],a['rank'],b['state'],b['rank'],int(high),outcome))
    write(out/'elegans.tsv','locus_id first tier1 second tier2 both_high outcome'.split(),rows)


def diagnostics(d,out,focus):
    near=defaultdict(list)
    for r in read(d/'proximal.tsv'):
        near[r['locus_id'],r['target']].append(r)
    distal={(r['locus_id'],r['target']):r for r in read(out/'distal.tsv')}
    lines=[]
    for t in read(out/'focus.tsv'):
        k,g=t['locus_id'],t['target']
        if k not in focus:
            raise ValueError('unexpected focus')
        distal_pair=distal[k,g]
        rows=near[k,g]
        selected=[r for r in rows if passes(r,False) and r['known']=='1']
        cuts=[int(r['right'])-int(r['left']) for r in selected]
        if cuts:
            sizes=[min(cuts),median(cuts),max(cuts)]
            homology=max([(int(r[sp+'m']),int(r[sp+'c'])) for r in selected for sp in 'ye'],
                         key=lambda x:(x[0],-x[1]))
        else:
            sizes=['.']*3
            homology=('.', '.')
        lines.append((k,g,distal_pair['result'],len(rows),len(selected),sum(passes(r,True) for r in selected),
                      *sizes,*homology,t['state'],t['decision']))
    write(out/'diagnostics.tsv',('locus_id target far_status n_tested n_weak n_high residue_min residue_median '
                                'residue_max best_body_matches best_body_columns state decision').split(),lines)


def score(d,out):
    tmpl=positions(d)
    calls=read(out/'calls.tsv')
    holdout(tmpl,calls,out)
    group={r['genome_id']:r['group_id'] for r in read(d/'groups.tsv')}
    prior={(r['locus_id'],r['target']):r for r in read(d/'previous.tsv')}
    old={r['locus_id']:r for r in read(d/'prior.tsv')}
    details=defaultdict(list)
    extra=defaultdict(list)
    for r in calls:
        k,g=r['locus_id'],r['target']
        if g in PLUS:
            p=dict(forward='.',ancestor='.',reciprocal='.',state='.')
            relation,decision=reconcile(r,p)
            extra[k].append(dict(r,group='elegans' if g=='elegans2' else g,prior='.',prior_alt='0',
                                 previous_veto=0,relation=relation,decision=decision))
            continue
        if g not in OUTER:
            continue
        p=prior[k,g]
        relation,decision=reconcile(r,p)
        rec=dict(r,group=group[g],prior=p['state'],prior_alt=p['alternate'],previous_veto=int(prior_veto(p)),
                 relation=relation,decision=decision)
        details[k].append(rec)
    if len(details)!=271 or any({r['target'] for r in rows}!=set(OUTER) for rows in details.values()):
        raise ValueError('missing outgroups')
    if len(extra)!=271 or any({r['target'] for r in rows}!=set(PLUS) for rows in extra.values()):
        raise ValueError('missing additional records')
    write(out/'plus.tsv',DETAIL,[tuple(r[z] for z in DETAIL) for k in sorted(extra) for r in extra[k]])
    check_assemblies(details,extra,out)
    write(out/'outgroups.tsv',DETAIL,[tuple(r[z] for z in DETAIL) for k in sorted(details) for r in details[k]])
    focus=[k for k in sorted(details) if k==P10 or old[k]['joined']!='.' or old[k]['historical']=='P09']
    write(out/'focus.tsv',DETAIL,[tuple(r[z] for z in DETAIL) for k in focus for r in details[k]+extra[k]])
    diagnostics(d,out,focus)
    modes=('baseline','prior_alt','strict','including_review','extra','merged','extra_review','merged_review')
    counts={m:Counter() for m in modes}
    evidence=[]
    for k in sorted(details):
        for mode in modes:
            panel=details[k]
            tier=mode
            if mode.startswith(('extra','merged')):
                tier='including_review' if mode.endswith('review') else 'strict'
                panel=panel+[dict(r,group='elegans' if mode.startswith('merged') and
                             r['target']=='rhopaloa' else r['group'])
                             for r in extra[k] if r['target']!='elegans2']
            r=evaluate(tier,panel)
            if k!=P10:
                if mode=='baseline' and any(names(old[k][s])!=names(r[i]) for i,s in enumerate(('joined','retained'))):
                    raise ValueError('earlier calls disagree '+k)
                c=counts[mode]
                c['n']+=1
                c['any_J']+=r[3]>0
                c['multi_J']+=r[3]>=2
                c[r[-1]]+=1
            evidence.append((k,mode,*r))
    write(out/'loci.tsv','locus_id mode J F J_groups n_groups added_J decision'.split(),evidence)
    fields='n any_J multi_J MULTIPLE ONE OPPOSED CONFLICT LONG UNKNOWN'.split()
    write(out/'overview.tsv',['mode']+fields,[(a,*(counts[a][f] for f in fields)) for a in modes])
    fields='n paired strict_J strict_F review_J review_F added_J added_F veto discordant'.split()
    report=[]
    for g in OUTER+PLUS:
        table=details if g in OUTER else extra
        rows=[r for k in table if k!=P10 for r in table[k] if r['target']==g]
        report.append((g,len(rows),sum(r['result']=='PAIRED' and r['target']==g and r['locus_id']!=P10
                                     for r in read(out/'distal.tsv')),
                       *(sum(r['state']==z and (r['rank']=='SUPPORTED')==high for r in rows)
                         for high in (True,False) for z in ('J','F')),
                       *(sum(r['state']==z and r['decision']=='HIGH' for r in rows) for z in ('J','F')),
                       sum(r['decision']=='VETO' for r in rows),sum(r['decision']=='CONFLICT' for r in rows)))
    write(out/'species.tsv',['target']+fields,report)


if __name__=='__main__':
    if len(sys.argv)==4 and sys.argv[1]=='prior':
        compile_prior(*map(Path,sys.argv[2:]))
    else:
        score(*map(Path,sys.argv[1:]))

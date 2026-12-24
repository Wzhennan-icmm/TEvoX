"""Join the fixed panels on locus, never transfer characters between loci."""
import csv
from collections import defaultdict, Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_period as period
from tevox_relic import write

PANELS = dict(genome=1811,strict=504,real=293,recut=12,trim=80)
ROW = ('panel locus_id original_ref start end original_class original_period '
       'clean_ref clean_family clean_class clean_period adjusted_p clean_score '
       'competitor competitor_score overlap_bp new_overlap_bp changed_ref '
       'prior_CDS veto geometry external_groups previous_shared family_review joint_review '
       'original_score original_adjusted_p original_competitor original_competitor_score').split()
METRICS = ('panel loci reference_changed mask_overlap decoy_best class_changed '
           'old_review clean_review past_repeat_filter coding_conflicts '
           'compatible_geometry joint_review').split()


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def index(path,keys=('locus_id',)):
    result = {}
    for r in rows(path):
        k = tuple(r[c] for c in keys)
        if k in result:
            raise ValueError('duplicate key in '+str(path))
        result[k] = r
    return result


def overlap(hit,masks):
    # The scanner reports native forward reference coordinates on both strands.
    return sum(max(0,min(int(hit['re']),hi)-max(int(hit['rs']),lo))
               for lo,hi in masks.get(hit['reference'],()))


def review(old,new,status,before,after,conflict,decoys):
    if before or after:
        return 'HOST_OVERLAP'
    if conflict:
        return 'CDS_CONFLICT'
    if new['veto_ref'] in decoys and new['decision']=='EXCLUDED_COMPETITOR':
        return 'HOST_COMPETITOR'
    if old['reference']!=new['reference'] or old['family']!=new['family']:
        return 'CHANGED_WINNER'
    if old['decision']!='HOMOLOGY_REVIEW' or new['decision']!='HOMOLOGY_REVIEW':
        return 'UPSTREAM_STOP'
    if status!='RESIDUAL_REVIEW':
        return 'REPEAT_OR_CLASS_STOP'
    return 'FAMILY_REVIEW_ONLY'


def main(v,run):
    ledger = index(v/'ledger.tsv')
    previous = index(v/'prior.tsv',('panel','locus_id'))
    masks,decoys = defaultdict(list),set()
    for r in rows(run/'purify/masks.tsv'):
        masks[r['reference']].append((int(r['start']),int(r['end'])))
        decoys.add(r['decoy'])
    refs = {r['reference']:r for r in rows(run/'purify/summary.tsv')}
    # A second independent CDS match check on the named product pairs.
    best = index(run/'transcripts/rbh.tsv',('yakuba','erecta'))
    risk = {(r['species'],r['gene']) for r in rows(run/'transcripts/caution.tsv')}
    audit = []
    for r in rows(run/'purify/evidence.tsv'):
        genes = {r['species'+i]:r['gene'+i] for i in ('1','2')}
        pair = genes['yakuba'],genes['erecta']
        audit.append([r['reference'],r['product'],*pair,int(pair in best),
                      int(bool(set(genes.items()) & risk)),r['start'],r['end']])
    write(run/'support.tsv','reference product yakuba erecta reciprocal TE_warning start end'.split(),audit)
    result,metrics = [],[]
    for p,n in PANELS.items():
        base = run/'screen'
        a,b = [base/t/p for t in ('original','clean')]
        old,new = period.source(a),period.source(b)
        oldclass,newclass = index(a/'summary.tsv'),index(b/'summary.tsv')
        obs = [index(f/'observations.tsv') for f in (a,b)]
        if list(old)!=list(new) or len(old)!=n:
            raise ValueError('mismatch in '+p)
        if p=='genome':
            genome = set(old)
        if p=='strict' and not set(old)<=genome:
            raise ValueError('unexpected strict panel')
        counts = Counter()
        for k,y in new.items():
            x = old[k]
            if (any(x[t]!=y[t] for t in ('n_loci','profile','groups','audit','size')) or
                obs[0][k,]['allele_sha256']!=obs[1][k,]['allele_sha256']):
                raise ValueError('allele or audit mismatch at '+k)
            if any(z['reference']!='.' and refs[z['reference']]['excluded']!='0' for z in (x,y)):
                raise ValueError('excluded winner at '+k)
            g = ledger[k,] if p in ('strict','genome') else {}
            history = previous.get(('genome' if p=='strict' else p,k),{})
            conflict = history.get('flag')=='CDS_CONFLICT'
            before,after = overlap(x,masks),overlap(y,masks)
            status = newclass[k,]['disposition']
            check = review(x,y,status,before,after,conflict,decoys)
            geometry = g.get('status','.')
            group = g.get('groups_J','.')
            veto = g.get('veto','.')
            shared = g.get('strong_pair','.')
            eligible = (p=='genome' and geometry=='GEOMETRY_ONLY' and veto=='.'
                        and y['family']+y['family_strand'] in shared.split(',')
                        and len(set(group.split(',')))>=2 and g['opposing_F']=='.'
                        and g['splice_alert']=='0' and check=='FAMILY_REVIEW_ONLY')
            changed = x['reference']!=y['reference']
            result.append([p,k,x['reference'],x['rs'],x['re'],x['decision'],oldclass[k,]['disposition'],
                           y['reference'],y['family'],y['decision'],status,y['p_adjusted'],y['score'],
                           y['veto_ref'],y['veto_score'],before,after,int(changed),int(conflict),veto,
                           geometry,group,shared,check,int(eligible),x['score'],x['p_adjusted'],
                           x['veto_ref'],x['veto_score']])
            for stat,flag in zip(METRICS[2:],(changed,before>0,y['veto_ref'] in decoys,
                    x['decision']!=y['decision'],x['decision']=='HOMOLOGY_REVIEW',
                    y['decision']=='HOMOLOGY_REVIEW',status=='RESIDUAL_REVIEW',
                    conflict,geometry=='GEOMETRY_ONLY',eligible)):
                counts[stat]+=int(flag)
        metrics.append([p,n,*(counts[z] for z in METRICS[2:])])
    write(run/'loci.tsv',ROW,result)
    write(run/'screen.tsv',METRICS,metrics)
    focus = []
    for row in result:
        r = dict(zip(ROW,row))
        if r['panel']=='strict':
            continue
        if (r['geometry']=='GEOMETRY_ONLY' or r['original_class'] in ('HOMOLOGY_REVIEW','UNAUDITED')
                or r['changed_ref'] or r['original_class']!=r['clean_class'] or r['competitor'] in decoys
                or r['overlap_bp'] or r['new_overlap_bp'] or r['prior_CDS'] or r['joint_review']):
            focus.append(row)
    write(run/'focus.tsv',ROW,focus)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))

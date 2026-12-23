"""Compare endpoint calls, matched single-pivot controls and inner ancestral bases."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import sys

from blind_bases import score as base_scores
from blind_generate import save
from blind_score import read, classify, evaluate, paired, changes

PLACEMENT = 'contig strand state start end'
FIELDS = 'locus_id genome_id ' + PLACEMENT
HEADER = ('panel method target group label n valid called correct exact negative_calls '
          'false_J false_F precision_pct recall_pct F1_pct negative_pct correct_depth3 correct_via_UV')


def coordinates(row):
    return tuple(row[k] for k in PLACEMENT.split())


def terminal(path, truth):
    rows = read(path, FIELDS)
    if rows.keys()-truth.keys() or any(key[1]!='Z' for key in rows):
        raise ValueError('non-terminal or unexpected prediction in '+str(path))
    return rows


def compare_arms(ref, prediction, additions):
    if set(ref)&set(additions) or prediction.keys()!=ref.keys()|additions.keys():
        raise ValueError('inconsistent treatment of baseline observations')
    for k, r in {**ref,**additions}.items():
        if coordinates(r)!=coordinates(prediction[k]):
            raise ValueError('changed endpoint at '+str(k))


def run(folder, output, panels):
    detail, metrics, deltas, counts, overlap, audit = [], [], [], [], [], []
    attribution = Counter()
    for panel in panels:
        work = folder/panel
        truth = read(work/'truth.tsv', FIELDS+' case valid tier seeds bin')
        n = 96 if panel=='A' else 288
        for g in 'UVZ':
            subset = [r for (_,t),r in truth.items() if t==g]
            if len(subset)!=n or sum(int(r['valid']) for r in subset)!=(n//2 if g=='Z' else 3*n//4):
                raise ValueError('invalid size for '+g)
        base = terminal(work/'multi/stage2/calls.tsv', truth)
        earlier = read(work/'multi/stage1/calls.tsv', FIELDS)
        if set(earlier)-set(truth) or any(k[1] not in 'UV' for k in earlier):
            raise ValueError('unexpected upstream calls')
        relay = read(work/'relay/candidates.tsv', FIELDS)
        if set(relay)-set(truth) or relay.keys() & (base.keys()|earlier.keys()):
            raise ValueError('unrecognized or repeated supplemental observation')
        relay = {k:r for k,r in relay.items() if k[1]=='Z'}
        arms = {'prior':base, 'prior_with_relay':{**base,**relay}}
        for label,sub in [('tip','tip'),('ancestor','prediction')]:
            added = terminal(work/sub/'calls.tsv', truth)
            combined = terminal(work/sub/'combined.tsv', truth)
            compare_arms(base, combined, added)
            decisions = read(work/sub/'audit.tsv', 'locus_id genome_id decision')
            if decisions.keys()!={k for k in truth if k[1]=='Z'}:
                raise ValueError('decision audit missing target loci')
            for k, item in decisions.items():
                r = truth[k]
                distance = 'distant' if int(r['tier'])>=3 else 'nearer'
                state = r['state'] if r['valid']=='1' else 'negative'
                outcome = classify(r, combined.get(k))
                attribution[panel,label,distance,state,item['decision'],outcome] += 1
            arms[label] = combined
            arms[label+'_only'] = added
        review = terminal(work/'prediction/review.tsv', truth)
        if review.keys() & arms['ancestor'].keys():
            raise ValueError('review cannot be an accepted observation')
        arms['ancestor_with_review'] = {**arms['ancestor'], **review}
        bits = {}
        for g in 'UV':
            rows,_ = evaluate(panel,'prior',g,truth,earlier,detail)
            metrics.extend(rows)
        for name,calls in arms.items():
            rows,bits[name] = evaluate(panel,name,'Z',truth,calls,detail)
            metrics.extend(rows)
        for old in ('prior','prior_with_relay','tip'):
            for r in paired(panel,bits[old],bits['ancestor']):
                deltas.append((panel,old,'ancestor',*r[3:]))
            for r in changes(panel,bits[old],bits['ancestor']):
                counts.append((panel,old,'ancestor',*r[3:]))
        new, pivot = arms['ancestor_only'], arms['tip_only']
        for group in ('all','distant'):
            def keep(s):
                return {k for k in s if group=='all' or int(truth[k]['tier'])>=3}
            a, t, r = map(keep,(new,pivot,relay))
            overlap.append((panel,group,len(a),len(t),len(r),len(a&t),len(a-t),len(t-a),
                            len(a&r),len(a-r),len(r-a),
                            sum(coordinates(new[k])!=coordinates(pivot[k]) for k in a&t),
                            sum(coordinates(new[k])!=coordinates(relay[k]) for k in a&r)))
        for k in sorted(set(new)|set(relay)|set(pivot)|set(review)):
            t = truth[k]
            row = new.get(k)
            parents = [] if not row else sorted(set(row.get('intermediates','.').split(','))&{'U','V'})
            bad = [h for h in parents if classify(truth[k[0],h],earlier.get((k[0],h))) not in ('exact','close')]
            audit.append((panel,k[0],t['tier'],t['case'],t['state'],t['seeds'],classify(t,relay.get(k)),
                          classify(t,pivot.get(k)),classify(t,row),classify(t,review.get(k)),','.join(parents) or '.',','.join(bad) or '.'))
    output.mkdir(parents=True)
    save(output/'metrics.tsv', HEADER, metrics)
    save(output/'overview.tsv', HEADER,(r for r in metrics if r[2]=='Z' and r[4] in ('all','distant')))
    save(output/'detail.tsv','panel method locus_id target outcome contig strand start end state depth immediate',detail)
    save(output/'paired.tsv','panel old new metric delta_pp low95_pp high95_pp defined_draws',deltas)
    save(output/'changes.tsv','panel old new stratum gained_true lost_true gained_false lost_false gained_via_UV gained_depth3',counts)
    save(output/'overlap.tsv','panel stratum new tip relay same_tip beyond_tip tip_only shared_relay beyond_relay relay_only differing_tip differing_relay', overlap)
    save(output/'supplement.tsv','panel locus_id tier case state seeds relay tip ancestor review via_UV invalid_prior',audit)
    save(output/'decisions.tsv','panel model distance expected decision outcome n',
         ((*key,n) for key,n in sorted(attribution.items())))
    base_scores(folder, output, panels)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('folder', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--panels',default='ABCDE')
    a = p.parse_args()
    run(a.folder,a.output,a.panels)

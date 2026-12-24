"""Count local nominations separately from cut accuracy and polarity."""
from pathlib import Path
from collections import defaultdict, Counter
import csv
import sys
from distal_live import FAR, NEAR, write

PANELS = dict(near=3, far=9, long=2, join=36, broken=36, duplicate=36, markers=21, interrupted=21)


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def evaluate(src,out):
    known = {(r['target'],r['locus_id']):int(r['cut']) for r in rows(src/'truth.tsv')}
    for r in rows(src/'markers.tsv'):
        known['markers',r['locus_id']] = int(r['test_cut'])
    if len(known)!=132:
        raise ValueError('missing calibration data')
    totals, details = [],[]
    for panel,n in PANELS.items():
        tests = list(rows(out/panel/'summary.tsv'))
        if len({(r['locus_id'],r['target']) for r in tests})!=n or len(tests)!=n:
            raise ValueError('invalid panel '+panel)
        counts = defaultdict(Counter)
        for r in tests:
            k = r['locus_id']
            truth = known.pop((panel,k),-1)
            candidate = int(r['candidate'])
            delta = abs(candidate-truth) if truth>=0 else None
            if (panel in ('near','join','markers')) != (delta is not None):
                raise ValueError('mismatched truth')
            if panel=='near' and NEAR[k]!=truth:
                raise ValueError('near projection changed')
            ok = r['decision']=='LOCAL_REVIEW'
            details.append([panel,k,r['target'],candidate,truth if truth>=0 else '.',
                            delta if delta is not None else '.',r['decision']])
            for group in ([panel,k[:5]] if panel=='join' else [panel]):
                c = counts[group]
                c['n']+=1
                c['review']+=ok
                if delta is not None:
                    c['known']+=1
                    c['exact']+=ok and delta==0
                    c['within2']+=ok and delta<=2
        for group,c in counts.items():
            totals.append([group,c['n'],c['review'],c['known'],
                           c['exact'] if c['known'] else '.',c['within2'] if c['known'] else '.'])
    if known:
        raise ValueError('unused calibration data')
    # The scan cropped 1,800 bases symmetrically from each oriented 6 kb window.
    cuts = {r['target']:1800+int(r['cut']) for r in rows(out/'far/features.tsv') if r['shift']=='0'}
    cross = []
    for r in rows(src/'cross.tsv'):
        if int(r['q_cut'])!=cuts[r['query']] or int(r['t_cut'])!=cuts[r['target']]:
            raise ValueError('stale cross-outgroup coordinates')
        a,b = r['from_q'],r['from_t']
        if '.' not in (a,b):
            dx,dy = abs(int(a)-int(r['t_cut'])),abs(int(b)-int(r['q_cut']))
            cross.append([r['query'],r['target'],dx,dy,int(max(dx,dy)<=6)])
    pairs = [(r['query'],r['target']) for r in rows(src/'cross.tsv')]
    if pairs!=[(x,y) for i,x in enumerate(FAR) for y in FAR[i+1:]]:
        raise ValueError('missing cross comparison')
    write(out/'performance.tsv','panel n review known exact_review within2_review'.split(),totals)
    write(out/'diagnostics.tsv','panel locus_id target candidate control distance decision'.split(),details)
    write(out/'mapped.tsv','query target target_delta query_delta within6'.split(),cross)


if __name__=='__main__':
    evaluate(*map(Path,sys.argv[1:]))

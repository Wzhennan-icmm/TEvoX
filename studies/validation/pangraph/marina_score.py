"""Compare cut localization using all eligible targets, never only detected ones."""
from collections import defaultdict
from pathlib import Path
import shutil
import sys

from marina_live import NEAR, BRIDGES, FAR, rows, write
from continuity_external import EXT

ARMS = ('reference','holdout','third')
MODES = ('linear','near','graph')
REPORT = ('dataset cohort method n accepted exact within2 wrong no_call false_transfer '
          'gained_vs_19 lost_vs_19 bridges conflicts broken_conflicts').split()
TRANSFERS = 'dataset cohort locus_id method bridges expected passed offset error broken_pass conflict broken_conflict'.split()
FOCUS = ('sample group left_anchor right_anchor outer_anchor left_peak right_peak separation '
         'forward reverse local reason registered_contig').split()


def archive(root,dest):
    for label,measured,raw,previous in [('reference','live','panel',root/'a19/TEvoX-validation/continuity'),
                                       ('holdout','holdrun','h2',dest/'h2'),
                                       ('third','thirdrun','h3',dest/'h3')]:
        target = dest/'bundle'/label
        target.mkdir()
        for name in ('truth','coordinates'):
            shutil.copyfile(dest/raw/(name+'.tsv'),target/(name+'.tsv'))
        for name in ('paths','anchors','features','network','sample','summary'):
            shutil.copyfile(dest/measured/(name+'.tsv'),target/(name+'.tsv'))
        for arm in EXT:
            (target/arm).mkdir()
            for name in ('features','summary'):
                shutil.copyfile(previous/arm/(name+'.tsv'),target/arm/(name+'.tsv'))
    score(dest/'bundle',dest/'bundle')


def concordance(first,second):
    """Apply the union only when there is no conflict."""
    accepted = {x for ok,x in (first,second) if ok}
    if len(accepted)==1:
        return True,accepted.pop(),False
    return False,-1,len(accepted)>1


def panel(src,run,label,used):
    locations = defaultdict(dict)
    for r in rows(src/'coordinates.tsv'):
        k,t = r['locus_id'],r['sample']
        if t in locations[k]:
            raise ValueError('duplicate source')
        locations[k][t] = r
    keys = {}
    for k,fields in locations.items():
        if not set([*NEAR,FAR])<=fields.keys():
            raise ValueError('missing donor')
        for t,limit in [('dm6',100000),(FAR,601)]:
            contig,position = fields[t]['contig'],int(fields[t]['cut'])
            if label=='third':
                limit = 50000
            if (t=='dm6' or label!='reference') and any(abs(position-p)<limit for p in used[t,contig]):
                raise ValueError('reused genomic context')
            used[t,contig].append(position)
        keys[k] = fields['dm6']['contig']+'_'+fields['dm6']['cut']
    baseline = {(a,r['locus_id']):r for a in EXT for r in rows(run/a/'summary.tsv')}
    graph = {(r['locus_id'],r['sample'],r['mode']):r for r in rows(run/'sample.tsv')}
    n = len(keys)
    if (label=='reference' and n!=96) or len(baseline)!=n*2:
        raise ValueError('incomplete controls')
    for r in rows(run/'paths.tsv'):
        k,t = r['locus_id'],r['sample']
        if k=='MARINA':
            if label!='reference' or (t not in NEAR and r['role']!='external'):
                raise ValueError('unregistered donor')
            continue
        if r['role']=='external':
            if t not in ('intact','interrupted') or int(r['center'])!=int(r['width'])//2:
                raise ValueError('proxy offset leaked')
        elif (t not in set(NEAR)|set(BRIDGES) or r['sha256']!=locations[k][t]['sha256']):
            raise ValueError('unknown or changed donor')
    out,seen = defaultdict(dict),set()
    for r in rows(src/'truth.tsv'):
        k,t,c = r['locus_id'],r['sample'],r['panel']
        if (k,t) in seen or k not in keys or t not in ('intact','interrupted'):
            raise ValueError('duplicate or missing control')
        seen.add((k,t))
        v = baseline[c if t=='intact' else c+'_break',keys[k]]
        if (v['decision'],v['candidate'])!=(r['alpha19'],r['alpha19_offset']):
            raise ValueError('baseline altered')
        out[k,t]['alpha19'] = (v['decision']=='LOCAL_REVIEW',int(v['candidate']))
        for mode in MODES:
            h = graph[k,t,mode]
            out[k,t][mode] = h['local']=='PASS',int(h['offset'])
        out[k,t]['info'] = r
    if len(seen)!=n*2:
        raise ValueError('lost a pair')
    for k in sorted(keys):
        orig,broken = out[k,'intact'],out[k,'interrupted']
        t = orig['info']
        x,n = int(t['expected']),int(t['bridges'])
        if not 216<=x<=264 or n!=len(set(BRIDGES)&locations[k].keys()):
            raise ValueError('invalid truth')
        for pair in (orig,broken):
            good,point,conflict = concordance(pair['alpha19'],pair['graph'])
            pair['union'] = good,point
            pair['conflict'] = conflict
        for mode in ('alpha19',*MODES,'union'):
            passed,point = orig[mode]
            yield [label,t['panel'],k,mode,n,x,int(passed),point,abs(x-point) if passed else '.',int(broken[mode][0]),
                   int(mode=='union' and orig['conflict']),int(mode=='union' and broken['conflict'])]


def score(src,run):
    used = defaultdict(list)
    detail = [r for name in ARMS for r in panel(src/name,run/name,name,used)]
    write(run/'transfers.tsv',TRANSFERS,detail)
    result = []
    for label in ARMS:
        for c in ('all','divergent','spaced'):
            cohort = [r for r in detail if (r[0]==label and (c=='all' or r[1]==c))]
            for mode in ('alpha19',*MODES,'union'):
                subset = [r for r in cohort if r[3]==mode]
                exact = {r[2] for r in subset if r[6] and r[8]==0}
                if mode=='alpha19':
                    baseline = exact
                called = sum(r[6] for r in subset)
                result.append([label,c,mode,len(subset),called,len(exact),
                               sum(r[6] and r[8]<=2 for r in subset),called-len(exact),
                               len(subset)-called,sum(r[9] for r in subset),
                               len(exact-baseline),len(baseline-exact),sum(r[4] for r in subset),
                               sum(r[10] for r in subset),sum(r[11] for r in subset)])
    write(run/'performance.tsv',REPORT,result)
    focus = []
    for r in rows(run/'reference/sample.tsv'):
        if r['locus_id']!='MARINA' or r['mode']!='graph':
            continue
        l,h = int(r['left_peak']),int(r['right_peak'])
        focus.append([r['sample'],r['group'],r['anchor_left'],r['anchor_right'],r['anchor_outer'],
                      l,h,abs(h-l),r['score'],r['reverse'],r['local'],r['reason'],r['contig']])
    if len(focus)!=11:
        raise ValueError('incomplete focal set')
    write(run/'focal.tsv',FOCUS,focus)


if __name__=='__main__':
    {'archive':archive,'replay':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

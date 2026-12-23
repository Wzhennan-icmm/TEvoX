"""Evaluate each independently drawn locus once per simulated target and method."""
import argparse
from collections import Counter,defaultdict
import csv
from pathlib import Path
from random import Random

from blind_generate import save,SEEDS


def read(file,fields):
    with file.open() as f:
        table = csv.DictReader(f,delimiter='\t')
        if not set(fields.split())<=set(table.fieldnames or []):
            raise ValueError('incomplete columns in '+str(file))
        rows = {}
        for row in table:
            k = row['locus_id'],row['genome_id']
            if k in rows or None in row or None in row.values():
                raise ValueError('duplicate locus or malformed record in '+str(file))
            rows[k] = row
        return rows


def classify(t,r):
    if r is None:
        return 'miss' if t['valid']=='1' else 'abstain'
    a,b = int(r['start']),int(r['end'])
    if (not 0<=a<=b or r['state']!=('F' if b>a else 'J') or
            r['strand'] not in ('+','-') or r.get('mask','.')!='.'):
        raise ValueError('invalid call')
    if t['valid']=='0':
        return 'negative_call'
    for field in ('contig','strand','state'):
        if r[field]!=t[field]:
            return 'wrong_'+field
    d = max(abs(a-int(t['start'])),abs(b-int(t['end'])))
    return 'exact' if not d else 'close' if d<=5 else 'wrong_cut'


def pct(value,total):
    return round(100*value/total,4) if total else '.'


def evaluate(panel,method,genome,truth,calls,details):
    by = defaultdict(Counter)
    bits = {}
    for key,t in sorted(truth.items()):
        lid,g = key
        if g!=genome:
            continue
        call = calls.get(key)
        result = classify(t,call)
        correct = int(result in ('exact','close'))
        valid = int(t['valid'])
        called = int(call is not None)
        distant = int(t['tier'])>=3
        depth = int(call.get('depth',0)) if call else 0
        via = bool(call and set(call.get('immediate','.').split(',')) & {'U','V'})
        bits[lid] = (valid,called,correct,int(distant),depth,via)
        fields = ('contig','strand','start','end','state','depth','immediate')
        details.append((panel,method,lid,g,result,*[(call or {}).get(f,'.') for f in fields]))
        strata = [('all','all'),('distance','distant' if distant else 'nearer'),
                  ('state',t['state'] if valid else 'negative'),
                  *((field,t[field]) for field in ('seeds','bin','tier','strand','case'))]
        if g=='Z':
            preceding = sum(int(truth[lid,h]['valid']) for h in 'UV')
            strata.append(('valid_previous',str(preceding)))
        for category in strata:
            acc = by[category]
            acc['n'] += 1
            acc['valid'] += valid
            acc['called'] += called
            acc['correct'] += correct
            acc[result] += 1
            acc['deep'] += depth==3 and correct
            acc['via'] += via and correct
            if called and not correct:
                acc['false_'+call['state']] += 1
    summary = []
    for (group,label),c in sorted(by.items()):
        n,v,a,x = (c[k] for k in ('n','valid','called','correct'))
        summary.append((panel,method,genome,group,label,n,v,a,x,c['exact'],c['negative_call'],
                        c['false_J'],c['false_F'],pct(x,a),pct(x,v),pct(2*x,v+a) if v else '.',
                        pct(c['negative_call'],n-v),c['deep'],c['via']))
    return summary,bits


def delta(pairs,ix):
    v = x = y = a = b = far = fx = fy = 0
    for i in ix:
        r,s = pairs[i]
        v += r[0]
        a += r[1]
        b += s[1]
        x += r[2]
        y += s[2]
        if r[3]:
            far += r[0]
            fx += r[2]
            fy += s[2]
    return (100*(y/b-x/a) if a and b else None,
            100*(y-x)/v if v else None,
            200*(y/(b+v)-x/(a+v)) if v else None,
            100*(fy-fx)/far if far else None)


def paired(panel,base,multi):
    if base.keys()!=multi.keys():
        raise ValueError('different panels')
    rng = Random(41)
    pairs = [(base[k],multi[k]) for k in sorted(base)]
    n = len(pairs)
    point = delta(pairs,range(n))
    draws = [delta(pairs,rng.choices(range(n),k=n)) for _ in range(2000)]
    for j,title in enumerate(('precision','recall','F1','distant_recall')):
        values = sorted(r[j] for r in draws if r[j] is not None)
        stats = ('.','.','.')
        if values and point[j] is not None:
            stats = tuple(round(x,4) for x in (point[j],values[max(0,int(.025*len(values))-1)],
                                                values[max(0,int(.975*len(values))-1)]))
        yield (panel,'base','multi',title,*stats,len(values))


def changes(panel,base,multi):
    for name in ('all','distant'):
        c = Counter()
        for k,r in base.items():
            if name=='distant' and not r[3]:
                continue
            s = multi[k]
            c['gain'] += s[2]>r[2]
            c['loss'] += s[2]<r[2]
            c['added_false'] += s[1]-s[2]>r[1]-r[2]
            c['removed_false'] += s[1]-s[2]<r[1]-r[2]
            c['gained_via'] += s[2]>r[2] and s[5]
            c['gained_deep'] += s[2]>r[2] and s[4]==3
        yield panel,'base','multi',name,*(c[x] for x in (
            'gain','loss','added_false','removed_false','gained_via','gained_deep'))


def trajectories(panel,truth,baseline,combined):
    """Audit each target and which intervening stages it actually requires."""
    for key,t in sorted(truth.items()):
        lid,g = key
        if g!='Z':
            continue
        row = combined.get(key)
        old = classify(t,baseline.get(key))
        new = classify(t,row)
        previous = sorted(set((row or {}).get('immediate','.').split(','))&{'U','V'})
        if any((lid,x) not in combined for x in previous):
            raise ValueError('dependency on a rejected intermediate')
        outcomes = [classify(truth[lid,x],combined.get((lid,x))) for x in 'UV']
        bad = [x for x in previous if outcomes['UV'.index(x)] not in ('close','exact')]
        yield (panel,lid,t['tier'],t['valid'],t['seeds'],*outcomes,old,new,
               (row or {}).get('depth','.'),','.join(previous) or '.',','.join(bad) or '.')


def run(root,output,panels):
    metrics,details,deltas,counts,checks = [],[],[],[],[]
    lineage = []
    for panel in panels:
        folder = root/panel
        truth = read(folder/'truth.tsv','locus_id genome_id case valid tier seeds bin strand state contig start end')
        n = 96 if panel=='A' else 288
        if (len(truth)!=3*n or
                any(sum(int(t['valid']) for (_,g),t in truth.items() if g==name)
                    != (n//2 if name=='Z' else 3*n//4) for name in 'UVZ')):
            raise ValueError('wrong panel size')
        paths = [('base_front','base-forward','Z'),('base','base','Z'),('single','single','Z'),
                 ('multi_front','multi/stage1/forward','UV'),
                 ('multi_front','multi/stage2/forward','Z'), ('multi','multi','UVZ')]
        routes = {}
        projected,accepted = {},{}
        for method,path,targets in paths:
            rows = read(folder/path/'calls.tsv','locus_id genome_id contig strand state start end')
            if rows.keys()-truth.keys() or set(k[1] for k in rows)-set(targets):
                raise ValueError('unknown target or locus')
            if method in ('base','multi'):
                accepted[method] = rows
            if method in ('base','single'):
                projected[method] = {k:tuple(r[c] for c in ('contig','strand','start','end','state'))
                                     for k,r in rows.items()}
            for g in targets:
                scores,routes[method,g] = evaluate(panel,method,g,truth,rows,details)
                metrics.extend(scores)
        lineage.extend(trajectories(panel,truth,accepted['base'],accepted['multi']))
        base,single = projected['base'],projected['single']
        checks.append((panel,len(base),len(single),len(base.keys()-single.keys()),
                       len(single.keys()-base.keys()),sum(base[k]!=single[k] for k in base.keys()&single.keys())))
        deltas.extend(paired(panel,routes['base','Z'],routes['multi','Z']))
        counts.extend(changes(panel,routes['base','Z'],routes['multi','Z']))
    output.mkdir(parents=True)
    header = ('panel method target group label n valid called correct exact negative_calls '
              'false_J false_F precision_pct recall_pct F1_pct negative_pct correct_depth3 correct_via_UV')
    save(output/'lineage.tsv','panel locus_id tier valid seeds U V base multi depth via_prior bad_prior',lineage)
    save(output/'metrics.tsv',header,metrics)
    save(output/'overview.tsv',header,(r for r in metrics if r[4] in ('all','distant')))
    save(output/'detail.tsv','panel method locus_id target outcome contig strand start end state depth immediate',details)
    save(output/'paired.tsv','panel old new metric delta_pp low95_pp high95_pp defined_draws',deltas)
    save(output/'changes.tsv','panel old new stratum gained_true lost_true gained_false lost_false gained_via_UV gained_depth3',counts)
    save(output/'agreement.tsv','panel base single base_only single_only discordant',checks)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--panel',choices=SEEDS,action='append')
    args = p.parse_args()
    run(args.root,args.output,args.panel or SEEDS)

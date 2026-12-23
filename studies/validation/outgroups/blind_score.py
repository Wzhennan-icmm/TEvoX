"""One vote per original locus, including abstentions and false junctions."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import random


def read(path):
    with path.open() as f:
        data = {}
        for r in csv.DictReader(f,delimiter='\t'):
            lid = r['locus_id']
            if lid in data:
                raise ValueError(f'duplicate locus in {path}')
            data[lid] = r
    return data


def compare(t, call):
    """Classify the result, retaining exactness. Coordinates are half open."""
    if call is None:
        return 'miss' if int(t['valid']) else 'abstain'
    a,b = int(call['start']),int(call['end'])
    if (call['genome_id'] != 'droAna2' or a < 0 or b < a or
            call['state'] != ('J' if b == a else 'F')):
        raise ValueError('malformed prediction')
    if not int(t['valid']):
        return 'negative_call'
    for field in ('contig','strand','state'):
        if t[field] != call[field]:
            return 'wrong_'+field
    delta = max(abs(a-int(t['start'])),abs(b-int(t['end'])))
    return 'exact' if delta == 0 else 'close' if delta <= 5 else 'wrong_cut'


def pct(x,n):
    return round(100*x/n,4) if n else '.'


def write(path, columns, rows):
    with path.open('x') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def evaluate(name, truth, calls, detail):
    if calls.keys()-truth.keys():
        raise ValueError('unknown locus')
    groups = defaultdict(Counter)
    bits = []
    for k, t in sorted(truth.items()):
        call = calls.get(k)
        result = compare(t,call)
        valid = bool(int(t['valid']))
        called = bool(call)
        ok = result in ('exact','close')
        bits.append((int(valid),int(called),int(ok)))
        detail.append((name,k,result,*(call[x] if called else '.' for x in
                                       ['contig','start','end','strand','state'])))
        strata = [('all','all'),('case',t['case']),('rate',t['rate']),('bin',t['bin']),
                  ('strand',t['strand']),('state',t['state'] if valid else 'negative')]
        for key in strata:
            cnt = groups[key]
            cnt['n'] += 1
            cnt['valid'] += valid
            cnt['called'] += called
            cnt['ok'] += ok
            cnt[result] += 1
            cnt['wrong_J'] += int(called and call['state']=='J' and not ok)
            cnt['wrong_F'] += int(called and call['state']=='F' and not ok)
    rows = []
    for (field, value), c in sorted(groups.items()):
        n, valid, called, ok = (c[k] for k in ('n','valid','called','ok'))
        rows.append([name,field,value,n,valid,called,ok,c['exact'],c['negative_call'],
                     c['wrong_J'],c['wrong_F'],pct(ok,called),pct(ok,valid),
                     pct(2*ok,called+valid) if valid else '.',pct(c['negative_call'],n-valid)])
    return bits, rows


def paired(values, old, new):
    """Resample loci, retaining shared errors and all abstentions."""
    rows = list(zip(values[old],values[new]))
    rng = random.Random(41)
    def difference(indices):
        a = b = both = m = n = 0
        for i in indices:
            (v,x,y),(_,xx,yy) = rows[i]
            a += x
            b += y
            m += xx
            n += yy
            both += v
        return 200*(n/(m+both)-b/(a+both)),100*(n/m-b/a)
    point = difference(range(len(rows)))
    draws = [difference(rng.choices(range(len(rows)),k=len(rows))) for _ in range(2000)]
    for i, name in enumerate(['F1','precision']):
        delta = sorted(d[i] for d in draws)
        yield old,new,name,round(point[i],4),round(delta[49],4),round(delta[1949],4)


def score(root, out, local, distal):
    truth = read(root/'input/truth.tsv')
    if len(truth) != 1536 or sum(int(t['valid']) for t in truth.values()) != 768:
        raise ValueError('incorrect truth panel')
    methods = {kind+'_'+k:root/'old'/k/f for k in ['k15','k11']
               for kind,f in [('cross','calls.tsv'), ('match','matching.tsv')]}
    for tag,folder in [('local',local), ('distal',distal)]:
        for k in ['k15','k11','both']:
            methods[tag+'_'+k] = folder/k/'calls.tsv'
    out.mkdir(parents=True)
    detail, scores, bits = [], [], {}
    for name,path in methods.items():
        bits[name], summary = evaluate(name,truth,read(path),detail)
        scores.extend(summary)
    write(out/'detail.tsv','method locus_id outcome contig start end strand state',detail)
    write(out/'metrics.tsv','method group label n valid called correct exact negative_calls '
          'false_J false_F precision_pct recall_pct F1_pct negative_called_pct',scores)
    write(out/'paired.tsv','old new metric delta_pp low95_pp high95_pp',
          (row for model in ['local_both','distal_both']
           for old in ['cross_k11','match_k11','local_both'] if old != model
           for row in paired(bits,old,model)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--local',type=Path)
    p.add_argument('--distal',type=Path)
    args = p.parse_args()
    score(args.folder,args.output,args.local or args.folder/'local',args.distal or args.folder/'distal')

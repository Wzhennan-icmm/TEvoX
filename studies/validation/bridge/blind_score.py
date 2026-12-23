"""Evaluate original and bridged predictions against held-out target coordinates."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from random import Random
import re

from blind_generate import write


def load(path,keys):
    rows = {}
    with path.open() as f:
        reader = csv.DictReader(f,delimiter='\t')
        if not set(keys.split())<=set(reader.fieldnames or ()):
            raise ValueError(f'missing fields in {path}')
        for row in reader:
            k = row['locus_id']
            if not k or k in rows or None in row or None in row.values():
                raise ValueError(f'invalid or duplicate locus in {path}')
            rows[k] = row
    return rows


def outcome(t,r):
    valid = int(t['valid'])
    if not r:
        return 'miss' if valid else 'abstain'
    a,b = int(r['start']),int(r['end'])
    if (r['genome_id']!='droAna2' or r['strand'] not in ('+','-') or not 0<=a<=b
            or r['state']!=('J' if a==b else 'F') or r.get('mask','.')!='.'):
        raise ValueError('invalid target call')
    if not valid:
        return 'negative_call'
    for field in ('contig','strand','state'):
        if t[field]!=r[field]:
            return 'wrong_'+field
    delta = max(abs(a-int(t['start'])),abs(b-int(t['end'])))
    return 'exact' if delta==0 else 'close' if delta<=5 else 'wrong_cut'


def percent(x,n):
    return round(100*x/n,4) if n else '.'


def evaluate(truth,profiles,calls,method):
    if calls.keys()-truth.keys():
        raise ValueError('predictions outside test panel')
    counters = defaultdict(Counter)
    result,bits = [],[]
    for k,t in sorted(truth.items()):
        profile = profiles[k]
        r = calls.get(k)
        valid,called = int(t['valid']),int(bool(r))
        category = outcome(t,r)
        correct = int(category in ('exact','close'))
        bits.append((valid,called,correct,int(profile['distant'])))
        details = [r[key] if r else '.' for key in ('contig','strand','state','start','end')]
        result.append([method,k,category,*details])
        strata = [('all','all'),('case',t['case']),('rate',t['rate']),('bin',t['bin']),
                  ('strand',t['strand']),('state',t['state'] if valid else 'negative'),
                  ('availability',profile['availability']),('bridges',profile['bridges']),
                  ('distance','distant' if profile['distant']=='1' else 'nearer')]
        if valid:
            strata.append(('matching',profile['matching']))
        for key in strata:
            c = counters[key]
            c['n'] += 1
            c['valid'] += valid
            c['called'] += called
            c['correct'] += correct
            c[category] += 1
            if called and not correct:
                c['false_'+r['state']] += 1
    metrics = []
    for (stratum,level),c in sorted(counters.items()):
        n,v,a,b = (c[k] for k in ('n','valid','called','correct'))
        metrics.append([method,stratum,level,n,v,a,b,c['exact'],c['negative_call'],
                        c['false_J'],c['false_F'],percent(b,a),percent(b,v),
                        percent(2*b,v+a) if v else '.',percent(c['negative_call'],n-v)])
    return bits,metrics,result


def difference(rows,indices):
    """Change in overall precision, recall, F1 and distant recall, in percentage points."""
    valid = called = correct = other_called = other_correct = 0
    distant_valid = distant_correct = distant_other = 0
    for i in indices:
        (v,c,x,f),(_,cc,xx,_) = rows[i]
        valid += v
        called += c
        correct += x
        other_called += cc
        other_correct += xx
        if f:
            distant_valid += v
            distant_correct += x
            distant_other += xx
    return ((100*(other_correct/other_called-correct/called) if called and other_called else None),
            (100*(other_correct-correct)/valid if valid else None),
            (200*(other_correct/(other_called+valid)-correct/(called+valid)) if valid else None),
            (100*(distant_other-distant_correct)/distant_valid if distant_valid else None))


def paired(bits,old,new,count=2000):
    rng = Random(41)
    rows = list(zip(bits[old],bits[new]))
    n = len(rows)
    point = difference(rows,range(n))
    draws = [difference(rows,rng.choices(range(n),k=n)) for _ in range(count)]
    for i,label in enumerate(['precision','recall','F1','distant_recall']):
        deltas = sorted(draw[i] for draw in draws if draw[i] is not None)
        p,lo,hi = '.','.','.'
        if point[i] is not None and deltas:
            p = round(point[i],4)
            lo = round(deltas[max(0,int(.025*len(deltas))-1)],4)
            hi = round(deltas[max(0,int(.975*len(deltas))-1)],4)
        yield [old,new,label,p,lo,hi,len(deltas)]


def changes(bits,old,new):
    for name in ('all','distant'):
        gains = losses = added_errors = removed_errors = 0
        for (_,a,x,f),(_,b,y,_) in zip(bits[old],bits[new]):
            if name=='distant' and not f:
                continue
            gains += y>x
            losses += x>y
            added_errors += b-y>a-x
            removed_errors += a-x>b-y
        yield [old,new,name,gains,losses,added_errors,removed_errors]


def run(folder,out,methods):
    truth = load(folder/'truth.tsv','locus_id case rate bin strand state valid contig start end')
    profiles = load(folder/'profiles.tsv','locus_id availability bridges matching distant')
    if (truth.keys()!=profiles.keys() or len(truth) not in (128,512)
            or sum(int(t['valid']) for t in truth.values())!=len(truth)//2):
        raise ValueError('test panel mismatch')
    configs = dict(base=folder/'base/calls.tsv')
    for arg in methods:
        name,_,path = arg.partition('=')
        if not path or not re.fullmatch('[a-zA-Z0-9_-]+',name) or name in configs:
            raise ValueError('expected distinct method names, example --method new=path/calls.tsv')
        configs[name] = Path(path)
    metrics,details,bits = [],[],{}
    for name,path in configs.items():
        calls = load(path,'locus_id genome_id contig strand state start end')
        bits[name],scores,rows = evaluate(truth,profiles,calls,name)
        metrics.extend(scores)
        details.extend(rows)
    pairs = [('base',name) for name in configs if name!='base']
    if 'new' in configs:
        pairs.extend((name,'new') for name in configs if name not in ('base','new'))
    out.mkdir(parents=True)
    write(out/'detail.tsv','method locus_id outcome contig strand state start end',details)
    write(out/'metrics.tsv','method group label n valid called correct exact negative_calls '
          'false_J false_F precision_pct recall_pct F1_pct negative_called_pct',metrics)
    write(out/'changes.tsv','old new stratum gained_true lost_true gained_false lost_false',
          (r for old,new in pairs for r in changes(bits,old,new)))
    write(out/'paired.tsv','old new metric delta_pp low95_pp high95_pp defined_draws',
          (r for old,new in pairs for r in paired(bits,old,new)))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--method',action='append',default=[],metavar='NAME=CALLS')
    args = p.parse_args()
    run(args.folder,args.output,args.method)

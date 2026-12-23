"""Audit detected groups without combining probes, genomes or datasets as events."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import sys


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path,cols,rows):
    with path.open('x',newline='') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(cols.split())
        out.writerows(rows)


def summarize(root,out):
    rows=[]
    for panel in ('old','gaps','long','single','islands','extra','network','simulation'):
        data=table(root/panel/'families.tsv')
        counts=Counter(r['status'] for r in data)
        groups={r['group'] for r in data if r['status']=='REPEAT_REVIEW'}
        rows.append((panel,len(data),counts['EXCLUDED'],counts['SATURATED'],counts['SOURCE_FLANK'],
                     counts['SOURCE_PAIR'],counts['FEW_COPIES'],
                     sum(min(int(r['paired1']),int(r['paired2']))>=2 for r in data),
                     counts['REPEAT_REVIEW'],len(groups),
                     sum(r['shared_dup_lengths']!='.' for r in data)))
    write(out/'summary.tsv','panel n excluded saturated flank pair insufficient raw_pair_2each review groups duplicate_length',rows)


def evaluate(root,out):
    truth={k:seq for k,seq in csv.reader((root/'ancestral.tsv').open(),delimiter='\t')}
    with (root/'consensus.tsv').open() as f:
        found=dict(csv.reader(f,delimiter='\t'))
    metrics=defaultdict(Counter)
    data=table(root/'simulation/families.tsv')
    if {r['locus_id'] for r in data}!=set(truth):
        raise ValueError('incomplete simulated output')
    for r in data:
        k=r['locus_id']
        mode=k.rsplit('_',1)[0]
        t=metrics[mode]
        t['n']+=1
        t['raw']+=min(int(r['paired1']),int(r['paired2']))>=2
        t['passed']+=r['status']=='REPEAT_REVIEW'
        t['dup6']+='6' in r['shared_dup_lengths'].split(',')
        if r['status']=='REPEAT_REVIEW':
            seq=found[r['group']]
            t['size']+=len(truth[k])
            t['called']+=sum(x!='N' for x in seq)
            t['exact']+=sum(x==y for x,y in zip(seq,truth[k]))
    cols=['n','raw','passed','dup6','size','called','exact']
    write(out/'accuracy.tsv','scenario '+' '.join(cols),([name]+[t[k] for k in cols] for name,t in sorted(metrics.items())))


if __name__=='__main__':
    root, out=map(Path,sys.argv[1:])
    evaluate(root,out)
    summarize(root,out)

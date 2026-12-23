"""Evaluate previously frozen calls against disjoint truth/metadata tables."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

PANELS = ['positive','split','shuffle','discordant','old','replicas','extra']
NEGATIVE = {'shuffle','discordant','other','reversal','spacing'}
REAL = {'old','replicas','extra'}


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def write(path, header, rows):
    with path.open('x') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def assess(v, d, panel):
    info = {}
    if panel=='positive':
        info = {r['pair']:r for r in read(v/'positive-calls.tsv')}
    if panel=='split':
        info = {r['locus_id']:r for r in read(v/'split-truth.tsv')}
    prev = {}
    if panel not in ['split','extra']:
        prev = {r['locus_id']:r for r in read(v/(panel+'-baseline.tsv'))}
    leads = defaultdict(list)
    for h in read(d/panel/'leads.tsv'):
        if h['status']=='REVIEW':
            leads[h['locus_id']].append(h)
    for call in read(d/panel/'pairs.tsv'):
        k = call['locus_id']
        base = info[k] if info else {}
        scenario = base.get('scenario',panel)
        positive = scenario not in REAL|NEGATIVE
        ref = base['reference'] if positive else '.'
        baseline = base['status'] if panel=='split' else prev[k]['status'] if prev else '.'
        old = (int(base['exact' if panel=='split' else 'detector']) if positive
               else int(baseline=='REVIEW') if baseline!='.' else '.')
        hs = leads[k]
        refs = {r['reference'] for r in hs}
        if bool(hs)!=(call['status']=='REVIEW') or len(refs)!=int(call['references']):
            raise ValueError('inconsistent leads')
        flags = (int(any((not positive or r['reference']==ref) and mode in [r['mode'],'either']
                         for r in hs)) for mode in ['SINGLE','SPLIT','either'])
        direct,chain,combined = flags
        top = int(call['top_reference']==ref) if positive else int(bool(hs))
        unique = combined and len(refs)==1
        yield dict(panel=panel, scenario=scenario, rate=base.get('rate','.'), locus=k,
                   truth=ref, old=old, old_status=baseline, status=call['status'], single=direct,
                   split=chain, combined=combined, top=top, unique=int(unique), any=int(bool(hs)),
                   wrong=int(bool(hs) and not combined), n_refs=len(refs), top_ref=call['top_reference'])


def aggregate(group, rows):
    for s in sorted({r[group] for r in rows}):
        data = [r for r in rows if r[group]==s]
        old = [r for r in data if r['old']!='.']
        counts = [sum(r[k] for r in data) for k in ['single','split','combined','top','unique','any','wrong']]
        yield [s, len(data), sum(r['old'] for r in old) if old else '.', *counts,
               sum(r['n_refs']>1 for r in data),
               sum(r['status']=='EXCLUDED' for r in data),
               sum(r['combined'] and not r['old'] for r in old) if old else '.',
               sum(r['old'] and not r['combined'] for r in old) if old else '.']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('results',type=Path)
    args = p.parse_args()
    d, v = args.results, args.source
    obs = [row for panel in PANELS for row in assess(v,d,panel)]
    write(d/'evaluation.tsv',' '.join(obs[0]),[list(r.values()) for r in obs])
    header = 'n previous single split combined top unique any wrong multi excluded gained lost'
    write(d/'summary.tsv','scenario '+header,aggregate('scenario',obs))
    write(d/'strata.tsv','panel rate '+header,([label,*r]
        for label, selected in [('positive',{'positive'}),('interrupt',{'insertion','deletion'})]
        for r in aggregate('rate',[r for r in obs if r['scenario'] in selected])))
    indexed = {r['locus_id']:r for r in read(v/'extra-info.tsv')}
    write(d/'extra-review.tsv','locus_id family pattern anchor status n_refs top_ref',
          ([r['locus'],*[indexed[r['locus']][k] for k in ['family','pattern','anchor']],
            r['status'],r['n_refs'],r['top_ref']] for r in obs if r['panel']=='extra'))
    details = []
    for k in ['P09','P10']:
        supported = []
        for source in ['Dyak.droYak2','Dere.droEre1']:
            q = k+'.'+source
            hits = [h for h in read(d/'old/hsps.tsv') if h['query']==q]
            top = max(hits,key=lambda h:float(h['bits']))
            eligible = [h for h in hits if float(h['bits'])>=27 and float(h['entropy'])>=4
                        and min(int(h['qe'])-int(h['qs']),int(h['re'])-int(h['rs']))>=24]
            supported.append({h['ref'] for h in eligible})
            details.append([k,source,len(hits),len(eligible),top['ref'],top['bits'],top['entropy']])
        for r in details[-2:]:
            r.append(len(set.intersection(*supported)))
    write(d/'priority.tsv','locus source hsps usable_hsps top_ref top_bits entropy shared_eligible_refs',details)


if __name__=='__main__':
    main()

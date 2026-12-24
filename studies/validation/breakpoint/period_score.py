"""Summarize fixed cohorts, retaining both ablation and guarded dispositions."""
from collections import Counter
from pathlib import Path
import csv
import math
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import write

SYNTHETIC = ['sim','holdout']
OBSERVED = ['trim','real','recut','strict','genome']
STAGES = ['original','three_unit','disposition']
FOCUS = set(('G002961 G003120 G005035 G005603 G006043 G001210 G001816 G004922 '
             'G002427 G003165 G006058 G005021 U000824').split())


def indexed(path):
    with path.open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    data = {r['locus_id']:r for r in rows}
    if not data or len(data)!=len(rows):
        raise ValueError('empty or duplicate records in '+str(path))
    return data


def positive(row,stage):
    return row[stage] in ('HOMOLOGY_REVIEW','RESIDUAL_REVIEW','UNAUDITED')


def interval(x,n):
    z = 1.95996398454
    mid = (x+z*z/2)/(n+z*z)
    delta = z*math.sqrt(x*(1-x/n)+z*z/4)/(n+z*z)
    return [round(x/n,6),round(max(0.,mid-delta),6),round(min(1.,mid+delta),6)]


def summarize(src,out):
    detail,counts,performance = [],[],[]
    for panel in OBSERVED+SYNTHETIC:
        data = indexed(out/panel/'summary.tsv')
        obs = indexed(out/panel/'observations.tsv')
        if panel in OBSERVED:
            for k,r in data.items():
                if k in FOCUS or positive(r,'original'):
                    a = obs[k]
                    detail.append((panel,*r.values(),a['matched_lags'],a['two_unit_lags']))
            for field in ['original','phase_test','review_class','disposition']:
                for result,n in sorted(Counter(r[field] for r in data.values()).items()):
                    counts.append((panel,field,result,n))
            continue
        truth = indexed(src/(panel+'-truth.tsv'))
        raw = indexed(out/panel/'features.tsv')
        if data.keys()!=truth.keys() or data.keys()!=raw.keys():
            raise ValueError('inconsistent truth')
        def eligible(k):
            return truth[k]['source'].startswith('TE')
        subsets = {s:[k for k,r in truth.items() if r['source']==s]
                   for s in sorted({r['source'] for r in truth.values()})}
        subsets['ALL_TE'] = [k for k in truth if eligible(k)]
        subsets['ORDINARY_TE'] = [k for k in truth if eligible(k) and truth[k]['source']!='TE_UNIT']
        subsets['NON_TE'] = [k for k in truth if not eligible(k)]
        for group,ids in subsets.items():
            for stage in STAGES:
                hits = [k for k in ids if positive(data[k],stage)]
                wrong = [k for k in hits if eligible(k) and
                         (raw[k]['reference']!=truth[k]['target'] or raw[k]['strand']!=truth[k]['strand'])]
                performance.append((panel,group,stage,len(ids),len(hits),len(wrong),*interval(len(hits),len(ids))))
    write(out/'performance.tsv','panel subset stage n flagged wrong_ref_or_strand rate lo95 hi95'.split(),performance)
    write(out/'counts.tsv','panel field category n'.split(),counts)
    write(out/'focus.tsv',
          ['cohort',*next(iter(data.values())),'matched_lags','two_unit_lags'],detail)


if __name__=='__main__':
    summarize(*map(Path,sys.argv[1:]))

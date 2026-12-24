"""Compare only prespecified joint, one-source and prior profiles on identical IDs."""
from collections import defaultdict
import csv
from pathlib import Path
import sys


def table(path):
    with path.open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    result={r['locus_id']:r for r in rows}
    if len(result)!=len(rows):
        raise ValueError('repeated locus in '+str(path))
    return result


def run(out):
    truth=table(out/'truth.tsv')
    prior=table(out/'mosaic.tsv')
    single=table(out/'single/summary.tsv')
    joint=table(out/'sim/summary.tsv')
    real=table(out/'real/summary.tsv')
    if (not truth.keys()==prior.keys()==single.keys()==joint.keys()
            or len(truth)!=204 or len(real)!=293 or sum(k.startswith('S') for k in real)!=23
            or 'U000824' not in real or 'U000885' in real):
        raise ValueError('panel mismatch')
    scores=defaultdict(list)
    for k,r in truth.items():
        states=[]
        for profile,data in [('mosaic',prior),('single',single),('joint',joint)]:
            row=data[k]
            if profile=='mosaic':
                called=row['status']=='HOMOLOGY_REVIEW'
                exact=row['top_ref']==r['target']
            else:
                if row['profile']!=profile:
                    raise ValueError('wrong simulation arm')
                called=row['decision']=='HOMOLOGY_REVIEW'
                exact=row['reference']==r['target'] and row['strand']==r['strand']
            states.append(int(called)*(1 if exact and r['kind']=='family' else -1))
        scores[r['kind'],r['length'],r['rate']].append(states)
        scores['family' if r['kind']=='family' else 'control','all','all'].append(states)
    with (out/'accuracy.tsv').open('w') as f:
        print('kind length rate n mosaic single joint only_joint only_single '
              'mosaic_wrong single_wrong joint_wrong'.replace(' ','\t'),file=f)
        for key,values in sorted(scores.items()):
            yes=[x.count(1) for x in zip(*values)]
            wrong=[x.count(-1) for x in zip(*values)]
            new=sum(b!=1 and c==1 for a,b,c in values)
            old=sum(b==1 and c!=1 for a,b,c in values)
            print(*key,len(values),*yes,new,old,*wrong,sep='\t',file=f)
    with (out/'rank.tsv').open('w') as f:
        print('locus_id\tspan\taligned_groups\tentropy\tmargin_bits\tp\tp_adjusted\tdecision',file=f)
        for k,row in sorted(real.items(),key=lambda item:(float(item[1]['p']),item[0])):
            delta=(int(row['score'])-max(int(row['runner_score']),int(row['veto_score'])))/100
            print(k,int(row['qe'])-int(row['qs']),row['aligned_groups'],row['entropy'],delta,
                  row['p'],row['p_adjusted'],row['decision'],sep='\t',file=f)


if __name__=='__main__':
    run(Path(sys.argv[1]))

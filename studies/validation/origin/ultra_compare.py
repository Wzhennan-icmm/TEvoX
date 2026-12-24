"""Post-hoc comparison of both profiles on real candidates. No additional calls."""
from pathlib import Path
import sys

from ultra_score import table


def margin(row):
    return (int(row['score'])-max(int(row['runner_score']),int(row['veto_score'])))/100


def description(r):
    tied=int(r['runner_score']==r['score'])
    return [r['reference'],r['strand'],int(r['qe'])-int(r['qs']),r['p'],margin(r),tied]


def compare(out):
    one=table(out/'pair/summary.tsv')
    both=table(out/'real/summary.tsv')
    if one.keys()!=both.keys() or len(one)!=293:
        raise ValueError('real profile mismatch')
    with (out/'profile-comparison.tsv').open('w') as f:
        fields=[p+'_'+field for p in ['single','joint'] for field in
                ('reference','strand','span','p','margin','tied')]
        print('locus_id','size',*fields,'same_reference','new_tie',sep='\t',file=f)
        for k,a in sorted(one.items()):
            b=both[k]
            if (a['size']!=b['size'] or a['audit']!=b['audit'] or a['profile']!='single'
                    or b['profile']!='joint'):
                raise ValueError('incompatible profiles')
            old,new=description(a),description(b)
            print(k,a['size'],*old,*new,int(old[0]==new[0]),int(new[-1] and not old[-1]),
                  sep='\t',file=f)


if __name__=='__main__':
    compare(Path(sys.argv[1]))

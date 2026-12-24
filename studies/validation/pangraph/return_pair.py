"""Compare the three return diagnostics without relaxing the shared-word gate."""
from pathlib import Path
import sys
from return_check import panel, read,write

FIELDS=('locus_id sample contig cut original sensitive same_pair full_span matching_left '
        'matching_right L_error R_error L_last12 R_last12 L_margin R_margin both_arms result').split()


def key(r):
    return r['locus_id'],r['sample']


def corroborate(r,error,chrom):
    return bool(r and r['contig']==chrom and abs(error)<=8 and int(r['endpoint_ties'])==1
                and int(r['margin'])>=12 and 4*int(r['matches'])>=3*int(r['columns'])
                and int(r['last48'])>=30 and int(r['last12'])==12)


def run(root,src,out):
    coords={r['key']:r for r in read(panel(root,'testsites')/'source.tsv')}
    shifts={r['key']:int(r['group_extension']) for r in read(panel(root,'cross')/'target_pair/extensions.tsv')}
    by_key={key(r):r for r in read(out/'verification.tsv')}
    alt={key(r):r for r in read(out/'sensitive/verification.tsv')}
    arms={(*key(r),r['arm']):r for r in read(src/'sensitive/extensions.tsv')}
    if set(by_key)!=set(alt):raise ValueError('missing projections')
    rows=[]
    for (k,t),r in sorted(alt.items()):
        initial=by_key[k,t]
        if any(initial[c]!=r[c] for c in ('cut','same_pair','contig')):
            raise ValueError('inconsistent target')
        a=coords[k]
        support=[]
        err=[]
        pair=[]
        for side,position in zip('LR',(int(a['start'])-shifts[k]+1,int(a['end'])+shifts[k]-1)):
            hit=arms.pop((k,t,side),{})
            e=int(hit['projection'])-position if hit else None
            support.append(corroborate(hit,e,a['contig']))
            err.append(e if e is not None else '.')
            pair.append(hit)
        ok=all(support)
        state=('NO_SPAN' if r['verdict']=='NO_SPAN' else 'NO_RETURN' if not ok else
               'WORD_CHANGED' if r['same_pair']=='0' else 'RECIPROCAL_SHORT')
        rows.append([k,t,r['contig'],r['cut'],initial['verdict'],r['verdict'],
                     *(r[x] for x in ('same_pair','full_span','matching_left','matching_right')),
                     *err,*(h.get(x,'.') for x in ('last12','margin') for h in pair),int(ok),state])
    if arms:raise ValueError('unmatched arm')
    write(out/'paired.tsv',FIELDS,rows)
    print((out/'paired.tsv').read_text())


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

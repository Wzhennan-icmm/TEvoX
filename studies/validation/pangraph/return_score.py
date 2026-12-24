"""Re-score a candidate after removing only one of two identical target copies."""
from return_check import panel, read, write, project, near, count, eligible, SHELL
from collections import defaultdict
from pathlib import Path
import sys

HEADER=('locus_id sample contig cut same_pair full_span matching_left matching_right '
        'left_error right_error verdict').split()


def score(root,measure,out):
    expected={r['key']:r for r in read(panel(root,'testsites')/'source.tsv')}
    src=panel(root,'cross')/'target_pair'
    loci=eligible(src)
    ext={r['key']:int(r['group_extension']) for r in read(src/'extensions.tsv')}
    words={(r['locus_id'],r['sample']):int(r['same_pair']) for r in read(measure/'words.tsv')}
    if words.keys()!=loci.keys():raise ValueError('inconsistent target list')
    hits=defaultdict(list)
    for r in read(measure/'alignments.tsv.gz'):
        if int(r['mapq'])<30 or int(r['matches'])*4<3*int(r['span']):continue
        d=project(r)
        if len(d)>=500:hits[r['target'],r['query']].append((r['contig'],r['strand'],d))
    rows=[]
    for (k,t),r in sorted(loci.items()):
        a=expected[k]
        cut=int(r['cut'])*(1 if r['strand']=='+' else -1)
        span=False
        left=right=0
        if len(hits[t,k])==1:
            c,z,d=hits[t,k][0]
            if (c,z)==(r['contig'],r['strand']):
                left=count(d,SHELL-48,SHELL)
                right=count(d,SHELL,SHELL+48)
                span=all(i in d and d[i][0]==cut+i-SHELL for i in range(SHELL-12,SHELL+12))
        errors=[]
        for arm in ('L','R'):
            obs=hits['yakuba',k+'.'+t+'.'+arm]
            error=None
            if len(obs)==1:
                c,z,d=obs[0]
                if c==a['contig'] and z=='+':
                    u=near(d,SHELL if arm=='L' else 0,arm=='L')
                    if u is not None:
                        edge=int(a['start'])-ext[k]+1 if arm=='L' else int(a['end'])+ext[k]-1
                        error=u-edge
            errors.append(error)
        result=('NO_SPAN' if not span or min(left,right)<30 else
                'WORD_CHANGED' if not words[k,t] else
                'NO_RETURN' if any(e is None or abs(e)>8 for e in errors) else 'RECIPROCAL_SHORT')
        rows.append([k,t,r['contig'],abs(cut),words[k,t],int(span),left,right,
                     *('.' if e is None else e for e in errors),result])
    write(out/'verification.tsv',HEADER,rows)
    print((out/'verification.tsv').read_text())


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))

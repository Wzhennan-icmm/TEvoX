"""Keep independent sources, alternative annotations and related groups explicit."""
from pathlib import Path
import sys
from compare import CLADE, by_locus, joint, names, read, joined


def integrate(v,out):
    out.mkdir()
    comp=v/'comparison'
    original=by_locus(comp/'blocks.tsv')
    primary=by_locus(v/'mosaic/real/summary.tsv')
    background=by_locus(v/'micro/scores.tsv')
    extended=by_locus(v/'extended/summary.tsv')
    separate=by_locus(comp/'separate/trees/expanded_strict/fit/loci.tsv')
    pooled=by_locus(comp/'pooled/trees/expanded_strict/fit/loci.tsv')
    union=set(original)|{k for k,t in separate.items() if t['unique_clade']==CLADE}
    if extended.keys()!=union or original.keys()!=background.keys():
        raise ValueError('inconsistent short-indel inputs')
    lines=[]
    for k in sorted(union):
        p=pooled[k]
        a=original.get(k,{})
        support=p['unique_clade']==CLADE
        if support and (p['zero_groups']!='.' or p['one_groups']=='.'):
            raise ValueError('unexpected long state on target branch')
        lines.append((k,a.get('block','.'),p['block_id'],int(k in original),int(separate[k]['unique_clade']==CLADE),
                      int(support),p['status'],p['one_groups'],p['zero_groups'],a.get('dm6_bp','.'),
                      *(a.get(g,'.') for g in ('yakGCA','yakGCF','ereGCA','ereGCF','santomea','teissieri','orena')),
                      primary.get(k,{}).get('status','.'),background.get(k,{}).get('p_adjusted','.'),
                      extended[k]['status']))
    joint.write(out/'markers.tsv',('locus_id old_block pooled_block original separate pooled status F_groups J_groups dm6_bp '
                'yakGCA yakGCF ereGCA ereGCF santomea teissieri orena initial_mosaic local_adjusted expanded_mosaic').split(),lines)
    splice=by_locus(v/'splice/splice.tsv')
    main={r['locus_id']:r for r in read(comp/'direction.tsv') if r['mode']=='expanded'}
    arms={r['locus_id']:r for r in read(v/'empty/loci.tsv') if r['mode']=='merged' and r['locus_id']!='U000885'}
    historical={k for k in primary if k.startswith('U') and k!='U000885'}
    if main.keys()!=historical or arms.keys()!=main.keys():
        raise ValueError('inconsistent long-allele panel')
    lines=[]
    for k,r in sorted(main.items()):
        arm=arms[k]
        s=splice.get(k,{}).get('decision','.')
        status=primary[k]['status']
        # A second method may corroborate a group, never create an extra group.
        f=names(r['retained'])|names(arm['F'])
        shared=names(r['joined']) & names(arm['J'])
        if status=='EXCLUDED':
            call='VETO'
        elif s=='SPLICE_COMPATIBLE':
            call='SPLICE_ALTERNATIVE'
        elif f or arm['decision']=='CONFLICT':
            call='OPPOSING_OR_LONG'
        elif r['pooled_decision']!='MULTI_JOIN' or arm['decision']!='MULTIPLE':
            call='INSUFFICIENT_GROUPS'
        elif status!='HOMOLOGY_REVIEW' or r['repeat_status']!='REPEAT_REVIEW':
            call='NO_FAMILY'
        else:
            call='REVIEW'
        lines.append((k,r['joined'],r['retained'],r['pooled_J'],r['pooled_decision'],
                      arm['J'],arm['F'],arm['n_groups'],arm['decision'],joined(shared),
                      status,r['repeat_status'],s,call))
    joint.write(out/'long.tsv',('locus_id projection_J projection_F projection_groups projection_decision '
                'arm_J arm_F arm_groups arm_decision both_J mosaic dispersed splice outcome').split(),lines)


if __name__=='__main__':
    integrate(*map(Path,sys.argv[1:]))

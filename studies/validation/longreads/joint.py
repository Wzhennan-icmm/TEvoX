"""Join family, orthology and molecule evidence. Dots are unmeasured."""
from pathlib import Path
import sys
from read_live import RUNS, read, write


def index(rows,fields):
    table={}
    for r in rows:
        key=tuple(r[f] for f in fields)
        if key in table:
            raise ValueError(f'duplicate {key}')
        table[key]=r
    return table


def combine(root):
    audit=index(read(root/'orth/audit.tsv'),['id'])
    calls=index(read(root/'reads/evidence.tsv'),['id','run'])
    bodies=index(read(root/'family/review.tsv'),['id'])
    sites=index(read(root/'orth/extra.tsv'),['locus_id','assembly'])
    names={'SRR12277927':'yakuba','SRR10523781':'erecta','SRR12282725':'santomea'}
    measures='independent plus minus opposed status'.split()
    diag='pair_exact all24_ungapped strong majority columns'.split()
    tips={}
    for run in names:
        path=root/'reads'/run/'tips.tsv'
        if path.exists():
            tips.update(index(read(path),['id','run']))
    header=['id','representative','source','core_bp','component','family_status',
            'background','exact_short','exact_long','two_short_review']
    extra=['projected','same_pair',*measures,*diag]
    result=[]
    for (k,),t in sorted(audit.items()):
        body=bodies[k,]
        if t['component']!=body['component'] or t['family_status']!=body['status']:
            raise ValueError('inconsistent family assignment at '+k)
        row=[t[c] if c!='core_bp' else body['length'] for c in header]
        for run in names:
            asm=RUNS[run][0]
            site=sites.get((k,asm),{})
            allele=site.get('allele','.')
            pair=site.get('same_pair','.') if allele in ('LONG','SHORT') else '.'
            r=calls.pop((k,run),None)
            detail=tips.pop((k,run),{})
            if r:
                if allele!=r['allele'] or r['assembly']!=asm or detail.get('n','0')!=r['independent']:
                    raise ValueError('inconsistent measurement '+k)
            elif detail or ((root/'reads'/run/'summary.tsv').is_file() and allele in ('LONG','SHORT')):
                raise ValueError('missing call '+k)
            row.extend([allele,pair,*[(r or {}).get(c,'.') for c in measures],
                        *[detail.get(c,'.') for c in diag]])
        row.append(int((k,t['source']) in sites))
        result.append(row)
    if tips or calls:
        raise ValueError('read measurements without family ID')
    write(root/'focus.tsv',header+[name+'_'+c for name in names.values() for c in extra]+['projection_tested'],result)
    print(len(result),'physical candidates,',sum(t['two_short_review']=='1' for t in audit.values()),
          'reviewed with two exact short species,',sum(t['exact_long']!='.' for t in audit.values()),
          'with a confirmed long allele in another species')


if __name__=='__main__':
    combine(Path(sys.argv[1]))

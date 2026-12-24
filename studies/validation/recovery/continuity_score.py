"""Paired comparison. Count each window, not each donor."""
from collections import Counter
from pathlib import Path
import sys
import shutil
from continuity_live import PANELS,NEW,tables,write
from continuity_external import EXT,FAR


def combine(ext,dest):
    # Extend truth and old calls only once after the external measurements.
    a = list(tables(dest/'truth.tsv'))
    b = list(tables(dest/'baseline.tsv'))
    if any(r['panel'] in EXT for r in a):
        raise ValueError('already merged')
    shutil.copyfile(ext/'external.tsv',dest/'external.tsv')
    for panel in EXT:
        shutil.copytree(ext/panel,dest/panel)
        for r in tables(ext/'external.tsv'):
            if r['species']==FAR and panel.split('_')[0]==r['panel']:
                a.append(dict(panel=panel,locus_id=r['locus_id'],target=FAR,divergence='.',
                              expected='.' if panel.endswith('_break') else r['offset']))
        for r in tables(ext/('baseline_'+panel)/'summary.tsv'):
            b.append(dict(panel=panel,locus_id=r['locus_id'],target=r['target'],
                          candidate=r['candidate'],decision=r['decision']))
    for name,rows in [('truth',a),('baseline',b)]:
        write(dest/(name+'.tsv'),list(rows[0]),[list(r.values()) for r in rows])


def score(src,out):
    def read(name):
        data = list(tables(src/(name+'.tsv')))
        index = {(r['panel'],r['locus_id'],r['target']):r for r in data}
        if len(data)!=len(index):
            raise ValueError('duplicate records')
        return index

    truth,old = read('truth'),read('baseline')
    labels = 'n old_review new_review gained lost old_exact new_exact old_within2 new_within2'.split()
    results,comparisons = [],[]
    for panel in PANELS+NEW+EXT:
        stats = {'.':Counter()}
        for r in tables(out/panel/'summary.tsv'):
            k,t = r['locus_id'],r['target']
            a,b = truth.pop((panel,k,t)),old.pop((panel,k,t))
            p = a['expected']
            before = b['decision']=='LOCAL_REVIEW'
            after = r['decision']=='LOCAL_REVIEW'
            if p!='.':
                dx,dy = (abs(int(h['candidate'])-int(p)) for h in [b,r])
            else:
                dx=dy='.'
            comparisons.append([panel,k,t,p,b['candidate'],r['candidate'],dx,dy,b['decision'],r['decision']])
            for div in (['.',a['divergence']] if panel in ['join','intact'] else ['.']):
                c = stats.setdefault(div,Counter())
                c['n']+=1
                c['old_review']+=before
                c['new_review']+=after
                c['gained']+=after and not before
                c['lost']+=before and not after
                if p!='.':
                    c['old_exact']+=before and dx==0
                    c['new_exact']+=after and dy==0
                    c['old_within2']+=before and dx<=2
                    c['new_within2']+=after and dy<=2
        for div,c in stats.items():
            results.append([panel,div,*[c.get(label,'.') for label in labels]])
    if old or truth:
        raise ValueError('unmatched measurements')
    write(out/'performance.tsv',['panel','divergence',*labels],results)
    write(out/'comparisons.tsv',
          'panel locus_id target expected old_candidate new_candidate old_distance new_distance old new'.split(),
          comparisons)


if __name__=='__main__':
    {'combine':combine,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))

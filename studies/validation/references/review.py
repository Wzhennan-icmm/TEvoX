"""Join independent candidate checks and report exclusions without fitting any topology."""
import argparse
from collections import Counter,defaultdict
import csv
import json
from pathlib import Path

from library import read
from prepare import candidates

OUTGROUP = ['droAna2','eugracilis','takahashii','suzukii','biarmipes','elegans','ficusphila']
RELATIVES = ['santomea','teissieri','orena']
MEL = ['dm6','droSim1','droSec1']


def panel(path):
    rows = list(read(path))
    if [r['id'] for r in rows] != [f'P{i:02d}' for i in range(1,15)]:
        raise ValueError(f'expected the full priority panel in {path}')
    return {r['id']:r for r in rows}


def review(v,out):
    labels=candidates()
    primary=panel(v/'polarity/results/distal/panel.tsv')
    extra=panel(v/'polarity/results/additional-distal/panel.tsv')
    libs={r['locus_id']:r for r in read(v/'library/results/loci.tsv')}
    if set(libs)!=set(labels):
        raise ValueError('incomplete library screen')
    repeat=defaultdict(list)
    for r in read(v/'library/gebert/overlaps.tsv'):
        repeat[r['locus_id']].append(r)
    copy=defaultdict(list)
    for r in read(v/'copies/copies.tsv'):
        copy[r['id']].append(r['distant_hsps'])
    patterns=Counter()
    out.mkdir(parents=True)
    with (out/'review.tsv').open('x') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        w(['id',*next(iter(labels.values())), 'remapped_of_4','shared_strong_refs',
           'replicated_strong_queries','distant_hsps','gebert_te_bp','gebert_cds_bp',
           *MEL,*RELATIVES,*OUTGROUP,'outgroup_form','screen'])
        for key in primary:
            rec=libs[key]
            maps=int(rec['mapped'])
            refs=int(rec['shared_unflagged_strong_refs'])
            hits=int(rec['mapped_strong'])
            genes=repeat[key]
            if len(genes)!=2 or len(copy[key])!=4:
                raise ValueError('incomplete audit')
            te,cds=[sum(int(item[k]) for item in genes) if all(
                    item['status']=='CHECKED' for item in genes) else '.' for k in ['TE_bp','CDS_bp']]
            distant=sum(map(int,copy[key])) if '.' not in copy[key] else '.'
            codes={**primary[key],**extra[key]}
            forms={codes[g] for g in OUTGROUP if codes[g] in ['F','J']}
            form=','.join(sorted(forms)) or '?'
            patterns[form]+=1
            if maps!=4:
                state='MAPPING_UNRESOLVED'
            elif not refs or not hits:
                state='NO_REPLICATED_TE_FAMILY'
            elif len([g for g in MEL if codes[g]=='J'])<2 or forms!={'J'}:
                state='INSUFFICIENT_POLARITY'
            else:
                state='CHECK_BOUNDARIES_AND_COPIES'
            w([key,*labels[key].values(),maps,refs,hits,distant,te,cds,
               *(codes[g] for g in MEL+RELATIVES+OUTGROUP),form,state])
    scores=[]
    for arm in ['strict','plus','combined']:
        for file in [v/'dual'/arm/'families.json',v/'excluded'/(arm+'.json')]:
            r=json.loads(file.read_text())
            base=r['full_sample']
            for split in sorted(r['stability']):
                scores.append([arm,file.parent.name=='excluded',base['informative_loci'],
                               len(r['families']),len(r['linkage']['blocks']),base['optimal_trees'],split,
                               *(r['bootstrap'][u]['common_support_pct'][split]
                                 for u in ['loci','blocks','families']),r['stability'][split]['stable']])
    with (out/'sensitivity.tsv').open('x') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('arm sequence_screen loci families blocks optima split loci_pct blocks_pct '
                   'families_pct stable'.split())
        w.writerows(scores)
    print(dict(patterns))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bundle',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    review(a.bundle,a.output)

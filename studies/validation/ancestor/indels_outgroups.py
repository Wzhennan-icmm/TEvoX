"""Separate support from the relatives, returns to all sources, and independent outgroup groups."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
from indels_pairs import read,table

GROUPS={'suzukii':'suzukii','biarmipes':'suzukii','takahashii':'takahashii',
        'ficusphila':'ficusphila','droAna2':'ananassae','elegans':'elegans','eugracilis':'eugracilis'}
RELATIVES={'santomea','teissieri','orena'}
CARRIERS={'droYak2','droEre1'}


def joined(s):
    return ','.join(sorted(s)) or '.'


def describe(calls,strict):
    outer={g for g in calls if g in GROUPS}
    close={g for g in calls if g in RELATIVES}
    short={g for g in outer if calls[g]=='J'}
    long=outer-short
    units={GROUPS[g] for g in short}
    strong={GROUPS[g] for g in short & strict}
    absent={g for g in close if calls[g]=='J'}
    result=('RETAINED_OR_CONFLICT' if long else 'RELATIVE_CONFLICT' if absent else
            'UNRESOLVED' if not short else 'ONE_GROUP' if len(units)<2 else
            'INCOMPLETE_RETURNS' if len(strong)<2 else 'REVIEW')
    return [joined(short),joined(long),joined(close-absent),joined(absent),len(units),len(strong),result]


def run(d,out):
    mapping=defaultdict(dict)
    for r in read(d/'forward'/'calls.tsv'):
        mapping[r['locus_id']][r['genome_id']]=r['state']
    support=defaultdict(dict)
    strict=defaultdict(set)
    anchors=defaultdict(lambda:defaultdict(set))
    for r in read(d/'reciprocal'/'anchors.tsv'):
        if r['result']=='MATCH':
            anchors[r['locus_id'],r['genome_id']][r['source']].add(r['side'])
    for r in read(d/'reciprocal'/'calls.tsv'):
        k,g=r['locus_id'],r['genome_id']
        support[k][g]=r['state']
        good={s for s,side in anchors[k,g].items() if side=={'L','R'}}
        if CARRIERS<=good and len(good-CARRIERS)>=2:
            strict[k].add(g)
    summary=[]
    for r in read(d/'context.tsv'):
        if r['panel']!='MULTIPLE': continue
        k=r['locus_id']
        initial=describe(mapping[k],set())
        summary.append((k,r['prior'],r['duplicate_length'],r['architecture'],r['exon_bp'],r['cds_bp'],
                        *initial[:2],*describe(support[k],strict[k])))
    fields=('locus_id prior duplicate_length architecture exon_bp cds_bp forward_J forward_F '
            'verified_J verified_F relatives_F relatives_J groups_J strong_groups status')
    table(out/'outgroups.tsv',fields,summary)
    print('direction',Counter(r[-1] for r in summary))
    print('outgroups',Counter(v for row in support.values() for g,v in row.items() if g in GROUPS))
    print('relatives',Counter(v for row in support.values() for g,v in row.items() if g in RELATIVES))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

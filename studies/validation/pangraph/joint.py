"""Join the measured panels by exact identifiers. No tree states are emitted."""
import csv
from collections import Counter
from pathlib import Path
import sys

FOCUS='G002961 G003120 G005035 G005603 G006043 U000824 R001713 K000001 K000002'.split()


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def index(path):
    data=rows(path)
    by_id={r['locus_id']:r for r in data}
    if len(by_id)!=len(data):
        raise ValueError(f'duplicate key in {path}')
    return by_id


def save(path,header,data):
    with path.open('w') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(header)
        out.writerows(data)


def run(ledger,root):
    old=index(ledger)
    raw=index(root/'copies/summary.tsv')
    scored=index(root/'nonauto/full/summary.tsv')
    pooled=index(root/'nonauto/full/pooled.tsv')
    if not raw.keys()==scored.keys()==pooled.keys():
        raise ValueError('unpaired panel')
    if {k for k in old if k.startswith('G')}!={k for k in raw if k.startswith('G')}:
        raise ValueError('historical G panel changed')
    outcomes=Counter()
    focus=[]
    for k,r in sorted(scored.items()):
        if int(raw[k]['raw'])!=int(r['copies'])+2 or raw[k]['copies']!=r['copies']:
            raise ValueError(f'copy count mismatch at {k}')
        outcomes[k[0],r['disposition'],pooled[k]['disposition']]+=1
        if k in FOCUS:
            geom=old.get(k,{})
            focus.append([k,*(geom.get(c,'.') for c in ('status','groups_J','screen')),
                          raw[k]['raw'],raw[k]['independent'],raw[k]['unflagged'],
                          *(r[c] for c in ('separate','eligible','carrier_warning','saturated',
                                            'architecture','tsd_blocks','terminal_blocks',
                                            'adjusted_p','disposition')),pooled[k]['disposition']])
    if len(focus)!=len(FOCUS):raise ValueError('missing focal record')
    save(root/'focus.tsv',('locus_id previous_status previous_groups previous_screen raw '
         'copy_blocks unflagged separate eligible carrier_warning saturated architecture '
         'tsd_blocks terminal_blocks adjusted_p primary pooled').split(),focus)
    save(root/'panels.tsv',['series','primary','pooled','n'],
         ([*key,n] for key,n in sorted(outcomes.items())))
    # Each orthology check must refer to the *same* structural representative.
    members={k:r['center'] for r in rows(root/'seeds/groups.tsv') for k in r['members'].split(',')}
    checks=rows(root/'testsites/transfer.tsv')
    for target in ('yakuba','erecta','ereGCA','dm6','droSim1','droSec1'):
        part=[r for r in checks if r['target']==target]
        if len(part)!=len(members) or {r['key']:r['center'] for r in part}!=members:
            raise ValueError(f'wrong witness set for {target}')
    print((root/'panels.tsv').read_text())


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))

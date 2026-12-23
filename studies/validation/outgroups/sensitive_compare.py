"""Compare the frozen k15+k11 distal calls with one diagnostic k10 run."""
import csv
from pathlib import Path
import sys


def table(path):
    with path.open() as f:
        return {r['locus_id']:r for r in csv.DictReader(f,delimiter='\t')
                if r['genome_id']=='droAna2'}


def read(calls, reverse):
    rows = table(calls/'calls.tsv')
    reasons = table(calls/'audit.tsv')
    checks = table(reverse/'loci.tsv')
    for key,row in rows.items():
        if checks[key]['state'] != row['state']:
            raise ValueError('check used a different state for '+key)
        row['result'] = checks[key]['result']
    return rows, reasons


def compare(a, b):
    if not a:
        return 'gained'
    if not b:
        return 'lost'
    if a['state'] != b['state']:
        return 'state_conflict'
    if any(a[k] != b[k] for k in ('contig','strand')) or any(
            abs(int(a[k])-int(b[k])) > 8 for k in ('start','end')):
        return 'displaced'
    return 'concordant'


def main(work, extra):
    old, a = read(work/'locate-distal',work/'reciprocal')
    new, b = read(extra/'locate',extra/'reciprocal')
    if a.keys() != b.keys():
        raise ValueError('different query panels')
    fields = ('state','contig','start','end','strand','result')
    out = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    out.writerow(['locus_id','comparison',*(prefix+'_'+k for prefix in ('base','k10')
                                            for k in ('reason',*fields))])
    for key in sorted(old.keys() | new.keys()):
        row = [key, compare(old.get(key),new.get(key))]
        for data, audit in ((old,a),(new,b)):
            row.extend([audit[key]['reason'],*(data.get(key,{}).get(k,'.') for k in fields)])
        out.writerow(row)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))

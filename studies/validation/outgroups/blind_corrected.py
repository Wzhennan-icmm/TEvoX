"""Post-hoc reverse-coordinate sensitivity check. Do not modify frozen results."""
import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from locate_fixed import crossings, oriented
from blind_score import evaluate, paired, read, write

PROJECT = crossings.project


def check():
    # Negative query positions 100..2300 on 2420 bp correspond to 120..2320
    # in target order. The first inner boundary projects to 10000+1200-120.
    paf = ['x', '2420','100','2300','-','chr','50000','10000','12200',
           '2200','2200','60','tp:A:P','cg:Z:2200=']
    raw = PROJECT(paf,20)
    fixed = PROJECT(oriented(paf),20)
    assert (raw['start'],raw['end']) == (11100,11120)
    assert (fixed['start'],fixed['end']) == (11080,11100)
    assert paf[2:4] == ['100','2300']
    paf[4] = '+'
    assert oriented(paf) == paf
    paf[4],paf[3] = '-', '2320'
    assert oriented(paf) == paf


def correct(root, work):
    counts = Counter()

    def project(row, typical):
        transformed = oriented(row)
        if row[4] == '-' and 'tp:A:P' in row and 40 <= int(row[11]) < 255:
            counts['reverse'] += 1
            if transformed != row:
                counts['asymmetric'] += 1
        return PROJECT(transformed, typical)

    # Only change the input frame to the archived projection function. All
    # subsequent filters, coordinate summaries and template checks are unchanged.
    with TemporaryDirectory(dir=work) as tmp, patch.object(crossings,'project',project):
        temp = Path(tmp)
        for name in crossings.TAXA:
            (temp/(name+'.bed')).touch()
        crossings.score(root/'k11',temp,temp/'fit',root/'input/templates.tsv',original=True)
        calls = read(temp/'fit/calls.tsv')
    return calls,counts


def run(archive, output):
    check()
    output.mkdir(parents=True)
    all_rows, differences, shifts = [], [], []
    for panel in ['B','C']:
        root = archive/panel
        corrected, counts = correct(root,output)
        truth = read(root/'input/truth.tsv')
        old = read(root/'old/k11/calls.tsv')
        distal = read(root/'distal/both/calls.tsv')
        values = {}
        for name, prediction in [('cross_k11',old),('fixed_k11',corrected),('distal_both',distal)]:
            values[name], rows = evaluate(name,truth,prediction,[])
            all_rows.extend([[panel,*row] for row in rows if row[1] in ('all','strand')])
        differences.extend([[panel,*r] for r in paired(values,'fixed_k11','distal_both')])
        same = corrected.keys() & old.keys()
        changed = sum(corrected[k] != old[k] for k in same)
        shifts.append([panel,counts['reverse'],counts['asymmetric'],len(same),changed,
                       len(corrected.keys()-old.keys()),len(old.keys()-corrected.keys())])
    write(output/'blind_corrected.tsv','panel method group label n valid called correct exact negative_calls '
          'false_J false_F precision_pct recall_pct F1_pct negative_called_pct',all_rows)
    write(output/'blind_corrected-paired.tsv','panel old new metric delta_pp low95_pp high95_pp',differences)
    write(output/'blind_corrected-changes.tsv','panel reverse_primary_mq40 asymmetric_clipping '
          'shared_calls changed_rows added removed',shifts)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    run(args.archive,args.output)

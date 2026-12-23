"""Collect across simulation panels without pooling or selecting the best method."""
import argparse
import csv
from pathlib import Path

from blind_generate import write


def collect(archive,out):
    out.mkdir(parents=True)
    for kind in ('metrics','paired','changes'):
        fields,rows = [],[]
        for panel in ('A','B','C'):
            with (archive/panel/'scored'/(kind+'.tsv')).open() as f:
                reader = csv.DictReader(f,delimiter='\t')
                if fields and reader.fieldnames!=fields:
                    raise ValueError('different score columns between panels')
                fields = reader.fieldnames
                for r in reader:
                    if kind=='metrics' and r['group'] not in ('all','distance'):
                        continue
                    if kind!='metrics' and r['new']!='new':
                        continue
                    rows.append([panel,*(r[k] for k in fields)])
        write(out/('blind-'+kind+'.tsv'),'panel '+' '.join(fields),rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    collect(args.archive,args.out)

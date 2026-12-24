"""Check declared primaries, observed aliases and controls against the audit."""
from collections import Counter
import csv
from pathlib import Path
import sys


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def summarize(root):
    out = []
    for genome in ('elegans', 'kikkawai', 'takahashii', 'biarmipes',
                   'santomea', 'teissieri', 'suzukii'):
        d = root/genome
        primary = set(Path(__file__).with_name('alias_'+genome+'.txt').read_text().split())
        records = rows(d/'records.tsv')
        status = {r['contig']:r['decision'] for r in rows(d/'audit.tsv')}
        aliases = rows(d/'aliases.tsv')
        counts = Counter(status.values())
        if (set(status) != {r['contig'] for r in records}
                or primary != {k for k,v in status.items() if v == 'PRIMARY'}
                or set(r['contig'] for r in aliases) != {k for k,v in status.items() if v == 'ALIAS'}):
            raise ValueError('inconsistent audit for '+genome)
        out.append([genome, len(records), sum(int(r['length']) for r in records),
                    *(counts[k] for k in ('PRIMARY', 'SHORT', 'AMBIGUOUS_BASES', 'NO_COMPONENT',
                                          'MULTIPLE', 'LOW_COMPLEXITY', 'OVERLAP', 'ALIAS')),
                    sum(int(r['length']) for r in aliases), sum(r['strand']=='-' for r in aliases)])
    with (root/'summary.tsv').open('w') as f:
        print('genome records bases primary short ambiguous no_component multiple low_complexity '
              'overlap aliases alias_bp reverse'.replace(' ', '\t'), file=f)
        for row in out:
            print(*row, sep='\t', file=f)


if __name__ == '__main__':
    summarize(Path(sys.argv[1]))

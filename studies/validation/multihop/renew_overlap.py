"""Report annotation overlap at the projected allele, separately from family inference."""
import csv
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import accumulate
from pathlib import Path
import sys


def overlap(index, species, contig, start, end):
    """Report all overlaps, including repeats nested within a longer annotation."""
    if (species, contig) not in index:
        yield ('OFF_PANEL', '.', '.', '.', '.')
        return
    records, starts, ends = index[species, contig]
    found = False
    for a, b, label in records[bisect_right(ends, start):bisect_left(starts, end)]:
        n = min(b, end) - max(start, a)
        if n > 0:
            status = 'BOTH_HALF' if 2*n >= max(end-start, b-a) else 'PARTIAL'
            yield (status, a, b, label, n)
            found = True
    if not found:
        yield ('NO_OVERLAP', '.', '.', '.', 0)


def run(folder, output):
    with (folder/'chromosomes.tsv').open() as f:
        panel = {(r['species'], r['contig']): [] for r in csv.DictReader(f, delimiter='\t')}
    with (folder/'te.bed').open() as f:
        for species, chrom, a, b, label in csv.reader(f, delimiter='\t'):
            panel[species, chrom].append((int(a), int(b), label))
    index = {}
    for key, records in panel.items():
        records.sort()
        index[key] = records, [r[0] for r in records], list(accumulate((r[1] for r in records), max))
    summary = Counter()
    with (folder/'both.tsv').open() as f, output.open('x', newline='') as out:
        table = csv.writer(out, delimiter='\t', lineterminator='\n')
        table.writerow('locus_id species contig x y status start end annotation overlap_bp'.split())
        for i, r in enumerate(csv.DictReader(f, delimiter='\t'), 1):
            species = {'erecta':'yakuba', 'yakuba':'erecta'}[r['species']]
            args = species, r['other'], int(r['x']), int(r['y'])
            rows = list(overlap(index, *args))
            for row in rows:
                table.writerow((f'R{i:06d}', *args, *row))
            summary['BOTH_HALF' if any(x[0] == 'BOTH_HALF' for x in rows) else rows[0][0]] += 1
    print('Second-side annotation per nomination', summary)


if __name__ == '__main__':
    run(*map(Path, sys.argv[1:]))

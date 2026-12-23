"""Score inner root sequences on the same A columns as an extant template."""
from collections import Counter
import csv
import gzip
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'multihop'))
from blind_generate import save
from blind_score import pct
from tevox_locate import fasta_records


def compare(anchor, expected, predicted):
    if (len(expected) != 2400 or len(anchor) != 2400 or len(predicted) != 2400 or
            set(expected)-set('ACGT-') or set(anchor)-set('ACGT') or set(predicted)-set('ACGTN')):
        raise ValueError('invalid inner root sequence')
    c = Counter()
    for a, b, p in zip(anchor, expected, predicted):
        if b == '-':
            c['inserted'] += 1
            continue
        c['columns'] += 1
        c['anchor_match'] += int(a == b)
        if p == 'N':
            c['masked'] += 1
            continue
        c['anchor_called_match'] += int(a == b)
        c['root_match'] += int(p == b)
        c['fixed'] += int(a != b and p == b)
        c['broken'] += int(a == b and p != b)
    return c


FIELDS = 'columns inserted anchor_match root_match masked anchor_called_match fixed broken'


def row(counts):
    n = counts['columns']
    called = n - counts['masked']
    return (*(counts[k] for k in FIELDS.split()),
            pct(counts['anchor_match'], n), pct(counts['root_match'], n),
            pct(counts['masked'], n), pct(counts['anchor_called_match'], called),
            pct(counts['root_match'], called))


def score(data, dest, panels):
    summary, details = [], []
    for p in panels:
        folder = data/p
        with gzip.open(folder/'latent.tsv.gz', 'rt') as f:
            latent = {r['locus_id']:r for r in csv.DictReader(f, delimiter='\t')}
        if len(latent) != (96 if p == 'A' else 288):
            raise ValueError('missing latent records')
        totals = Counter()
        seen = set()
        roots = folder/'prediction/roots.fa'
        for name, seq in fasta_records(roots if roots.exists() else roots.with_suffix('.fa.gz')):
            if not name.endswith('.root'):
                continue
            locus = name[:-5]
            if locus not in latent or locus in seen:
                raise ValueError('unexpected inner root query')
            seen.add(locus)
            entry = latent[locus]
            c = compare(entry['anchor'],entry['inner_root'],seq.decode())
            details.append((p,locus,*row(c)))
            totals.update(c)
        summary.append((p,len(latent),len(seen),*row(totals)))
    header = FIELDS+' anchor_pct root_pct masked_pct anchor_on_called_pct root_on_called_pct'
    save(dest/'bases.tsv','panel loci emitted '+header,summary)
    save(dest/'by_locus.tsv','panel locus_id '+header,sorted(details))


if __name__ == '__main__':
    score(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])

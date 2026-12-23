"""Post-hoc audit of true forward candidates at Z, independent of prediction and scoring."""
import argparse
from collections import Counter,defaultdict
import csv
from pathlib import Path

from blind_generate import save,SEEDS
from blind_score import read,classify


def audit(root,panel):
    truth = read(root/'truth.tsv','locus_id genome_id tier valid state contig strand start end')
    stage = root/'multi'/'stage2'
    forward = read(stage/'forward'/'calls.tsv','locus_id genome_id state contig strand start end')
    status = read(stage/'audit.tsv','locus_id genome_id status')
    queries = read(stage/'return'/'audit.tsv','locus_id genome_id query')
    matches = defaultdict(set)
    with (stage/'return'/'tracks.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['paired']=='MATCH':
                matches[row['query']].add(row['ref'])
    for tier in range(1,5):
        counts = Counter()
        for key,t in truth.items():
            if key[1]!='Z' or int(t['tier'])!=tier or t['valid']!='1':
                continue
            counts['valid'] += 1
            if classify(t,forward.get(key)) not in ('close','exact'):
                counts['missing_or_wrong'] += 1
                continue
            s = status[key]['status']
            if s=='UNRESOLVED':
                hits = matches[queries[key]['query']]
                n = len(hits.intersection('ABCD'))
                s = 'origins_'+str(n) if n<2 else 'other_unresolved'
            counts[s] += 1
        reasons = ('missing_or_wrong','SINGLE_LINEAGE','origins_0','origins_1','other_unresolved',
                   'CONFLICT','BROKEN_PATH','SUPPORTED')
        if counts['valid']!=sum(counts[r] for r in reasons):
            raise ValueError('unknown disposition of forward candidates')
        yield (panel,tier,counts['valid'],*(counts[r] for r in reasons))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    save(a.output,'panel tier valid missing_or_wrong single_lineage origins_0 origins_1 '
         'other_unresolved conflict broken_path supported',
         (r for panel in SEEDS for r in audit(a.root/panel,panel)))

"""Distinguish recovery, ranking ties, unique winners and sole reference leads."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
from copy_summary import keyed, table


def run(data, results, output):
    archived = keyed(data/'positive-baseline.tsv')
    with (results/'evaluation.tsv').open() as f:
        eval_rows = list(csv.DictReader(f,delimiter='\t'))
    summary = []
    for panel in ['positive','split','old','replicas','extra']:
        candidates = defaultdict(dict)
        with (results/panel/'leads.tsv').open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['status']!='REVIEW':
                    continue
                scores = candidates[r['locus_id']]
                scores[r['reference']] = max(float(r['score']),scores.get(r['reference'],0))
        selected = [r for r in eval_rows if r['panel']==panel and r['any']=='1']
        if set(r['locus'] for r in selected)!=set(candidates):
            raise ValueError('mismatched leads')
        ties, winners, recovered, exact, sole, tie_contains = 0,0,0,0,0,0
        for r in selected:
            scores = candidates[r['locus']]
            best = {ref for ref,x in scores.items() if x==max(scores.values())}
            if r['top_ref'] not in best:
                raise ValueError('best score not present')
            ties += len(best)>1
            winners += len(best)==1
            sole += len(scores)==1
            recovered += r['truth'] in scores
            exact += len(best)==1 and r['truth'] in best
            tie_contains += len(best)>1 and r['truth'] in best
        known = panel in ['positive','split']
        old_top = sum(archived[r['locus']]['status']=='REVIEW' and
                      archived[r['locus']]['reference']==r['truth']
                      for r in eval_rows if r['panel']==panel) if panel=='positive' else '.'
        summary.append(dict(panel=panel,leads=len(selected),sole=sole,first_ties=ties,first_alone=winners,
                            truth_any=recovered if known else '.',truth_in_tie=tie_contains if known else '.',
                            truth_first_alone=exact if known else '.',
                            truth_first=sum(int(r['top']) for r in selected) if known else '.',
                            archived_first=old_top))
    table(output,summary)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for option in ['data','results','output']:
        p.add_argument(option,type=Path)
    run(**vars(p.parse_args()))

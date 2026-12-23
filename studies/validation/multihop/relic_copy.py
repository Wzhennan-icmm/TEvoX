"""Cross-check every rescued reference in the four additional assemblies."""
from pathlib import Path
import argparse
from copy_summary import SAMPLES, keyed, replay, table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='copy/ with BEDs, assembly PAFs, masks and run data')
    parser.add_argument('result', type=Path, help='directory containing the new extra-review.tsv')
    args = parser.parse_args()
    folder = args.result/'recheck'
    folder.mkdir()
    panel = {k:r for k,r in keyed(args.result/'extra-review.tsv').items() if r['status']=='REVIEW'}
    rows = []
    for sample in SAMPLES:
        replay(args.archive, sample, folder)
        calls = keyed(folder/sample/'audit.tsv')
        if calls.keys()!=panel.keys():
            raise ValueError('copy panel is not exactly the set of rescued lead IDs')
        for k,r in panel.items():
            r[sample] = calls[k]['status']
        rows.append(dict(sample=sample, total=len(calls),
                         forward=sum(c['contig']!='.' for c in calls.values()),
                         accepted=sum(c['status']=='PASS' for c in calls.values())))
    table(args.result/'copy-overview.tsv',rows)
    for r in panel.values():
        r['n_pass'] = sum(r[s]=='PASS' for s in SAMPLES)
    table(args.result/'copy-leads.tsv',list(panel.values()))


if __name__=='__main__':
    main()

"""Cross-check the fixed direct-chain cohort without moving any cut."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from statistics import mean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_orthology as orth
import tevox_verify as verify


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ['manifest', 'direct', 'output']:
        p.add_argument('--'+k, type=Path, required=True)
    args = p.parse_args()
    genomes = orth.tables(args.manifest, ('fasta','te_annotation'))
    with args.direct.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    args.output.mkdir(parents=True)
    decisions = {}
    for g in sorted({r['target'] for r in rows}):
        cohort = []
        for r in rows:
            if r['target'] != g:
                continue
            item = dict(locus_id=r['id'], query='q'+r['id'])
            for k in 'source member source_contig source_start source_end strand contig start end'.split():
                item[k] = r[k]
            cohort.append(item)
        params = argparse.Namespace(target=g, threads=2, makeblastdb='makeblastdb',
                                    blastn='blastn', minimap2='minimap2')
        out = args.output/g
        out.mkdir()
        decisions.update(verify.screen(params, cohort, genomes, out))
    report = dict(counts=Counter(decisions.values()))
    for key in ['all','supported','masked']:
        subset = [r for r in rows if key == 'all' or
                  (decisions[r['id']] == 'SUPPORTED') == (key == 'supported')]
        comparable = [r for r in subset if r['old_center_bp'] != '.']
        report[key] = dict(total=len(subset), comparable=len(comparable),
                           within10=sum(float(r['old_max_bp']) <= 10 for r in comparable),
                           center_bp=mean(float(r['old_center_bp']) for r in comparable)
                           if comparable else None)
    (args.output/'summary.json').write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(report)


if __name__ == '__main__':
    main()

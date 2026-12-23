"""Apply the whole-assembly crossing and neighborhood check to new outgroup cuts."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_verify as v
import tevox_orthology as orth


def cohort(args, genomes):
    chosen = {}
    with (args.refined/'evidence.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row[args.target] != '0' or args.target not in row['new_calls'].split(','):
                continue
            pos, = [x.split('/', 1)[1] for x in row['positions'].split(',') if x.startswith(args.target+'/')]
            chosen[row['locus_id']] = pos
    assignments = {}
    with gzip.open(args.refined/'audit.tsv.gz', 'rt') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            lid = r['locus_id']
            if (r['target'] == args.target and r['result'] == 'JOIN' and r['strand'] in '+-' and
                    chosen.get(lid) == f"{r['contig']}:{r['new_start']}-{r['new_end']}"):
                key = r['strand'], r['source'], r['member']
                if lid not in assignments or key < assignments[lid][0]:
                    assignments[lid] = key, r
    wanted = {(g, m): None for (_, g, m), r in assignments.values()}
    for g, (_, bed) in genomes.items():
        with bed.open() as f:
            for c, a, b, m, *_ in csv.reader(f, delimiter='\t'):
                if (g, m) in wanted:
                    wanted[g,m] = c, a, b
    selected = []
    for lid, ((sign, g, m), r) in sorted(assignments.items()):
        c, a, b = wanted[g,m]
        selected.append(dict(locus_id=lid, query=f'q{len(selected)+1}', source=g, member=m,
                             source_contig=c, source_start=a, source_end=b, strand=sign,
                             contig=r['contig'], start=r['new_start'], end=r['new_end']))
    if set(chosen) != set(assignments):
        raise ValueError('missing oriented chain source')
    return selected


def main():
    import subprocess
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ['refined', 'manifest', 'output']:
        p.add_argument('--'+arg, required=True, type=Path)
    p.add_argument('--db', required=True)
    p.add_argument('--blastn', default='blastn')
    p.add_argument('--minimap2', default='minimap2')
    p.add_argument('--target', default='droAna2')
    a = p.parse_args()
    genomes = orth.tables(a.manifest, ('fasta','te_annotation'))
    data = cohort(a, genomes)
    d = a.output
    d.mkdir(parents=True)
    v.extract(data, genomes, d)
    subprocess.run([a.blastn, *v.BLAST, '-db', a.db, '-query', str(d/'inner.fa'),
                    '-num_threads','2','-out',str(d/'hits.tsv')], check=True)
    with (d/'outer.paf').open('w') as f:
        subprocess.run([a.minimap2, *v.MAPPER, '-t','2', str(genomes[a.target][0]), str(d/'outer.fa')],
                       stdout=f, check=True)
    decisions = v.compare(data, d, d/'audit.tsv')
    (d/'decisions.json').write_text(json.dumps(decisions, indent=2)+'\n')
    print(decisions)


if __name__ == '__main__':
    main()

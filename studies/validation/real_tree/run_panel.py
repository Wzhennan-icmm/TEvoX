#!/usr/bin/env python3
"""Construct TEvoX states for one or more non-overlapping genome panels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2) + '\n')


def panel(base, args):
    base = base.resolve()
    genomes = base / 'genomes.tsv'
    with genomes.open() as f:
        genomes_by_id = {r['genome_id']: base / r['fasta']
                         for r in csv.DictReader(f, delimiter='\t')}
    pafs = base / 'alignments.tsv'
    def align(pair):
        q, t = pair
        path = base / (q + '_' + t + '.paf')
        cmd = [str(args.minimap2), '-x', 'asm20', '-c', '--eqx', '--secondary=no',
               '-t', '1', str(genomes_by_id[t]), str(genomes_by_id[q])]
        if not path.exists():
            tmp = path.with_suffix('.paf.part')
            with tmp.open('wb') as out, path.with_suffix('.log').open('wb') as log:
                subprocess.run(cmd, stdout=out, stderr=log, check=True)
            tmp.replace(path)
        print(base.name, q, t, path.stat().st_size, flush=True)
        return (q, t, 'paf', path.name)
    with ThreadPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(align, itertools.combinations(genomes_by_id, 2)))
    with pafs.open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['query_id','target_id','format','path'])
        writer.writerows(rows)
    if args.align_only:
        return
    dest = base / 'native'
    dest.mkdir(exist_ok=False)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        prefix = Path(tmp) / 'graph'
        cmd = [str(args.tevox), 'graph', '--manifest', str(genomes), '--alignments',
               str(pafs), '--gzip-output', '--output', str(prefix)]
        with (dest/'tevox.log').open('wb') as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        for suffix in ['states.tsv.gz', 'run.json']:
            source = Path(str(prefix) + '.' + suffix)
            source.replace(dest / suffix)
    run = json.loads((dest/'run.json').read_text())
    record = dict(aligner=subprocess.check_output([args.minimap2, '--version'], text=True).strip(),
                  command='minimap2 -x asm20 -c --eqx --secondary=no -t 1 TARGET.fa QUERY.fa',
                  engine=run['version'], binary_sha256=sha(args.tevox), counts=run['counts'],
                  inputs=[dict(file=Path(r['path']).name, sha256=r['sha256']) for r in run['input_files']],
                  states_sha256=sha(dest/'states.tsv.gz'))
    save(dest/'record.json', record)
    print('completed', base.name, record['counts'].get('loci'), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panels', nargs='+', type=Path)
    parser.add_argument('--minimap2', required=True, type=Path)
    parser.add_argument('--tevox', required=True, type=Path)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--align-only', action='store_true')
    args = parser.parse_args()
    for directory in args.panels:
        panel(directory, args)

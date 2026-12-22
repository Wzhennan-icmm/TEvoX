#!/usr/bin/env python3
"""Compare methods after state reconstruction, never supplying the reference to inference."""
import argparse
import gzip
import json
import subprocess
import sys
from pathlib import Path
from run_panel import save, sha
from score import score

REFERENCES = {
    'primates': '(calJac4,((rheMac10,papAnu4),(ponAbe3,(gorGor6,(hg38,panTro6)))));',
    'flies': '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));',
}
OUTGROUP = {'primates': 'calJac4', 'flies': 'droAna2'}


def combine(panels, out, group):
    """Use disjoint panels only. Keep all state fields and unique physical keys."""
    header = None
    records = {}
    if len(set(x.name for x in panels)) != len(panels):
        raise ValueError('repeated panel name')
    if group == 'flies' and len(panels) != 1:
        raise ValueError('use a single fly panel')
    if group == 'primates':
        intervals = {}
        for directory in panels:
            manifest = json.loads((directory.parent / 'regions.json').read_text())
            for db, regions in manifest.items():
                info = regions[directory.name]
                key = (db, info['contig'])
                a, b = info['start'], info['end']
                if any(a < hi and lo < b for lo, hi in intervals.get(key, [])):
                    raise ValueError('reused or overlapping genomic windows')
                intervals.setdefault(key, []).append((a, b))
    with gzip.open(out, 'wb', compresslevel=1) as writer:
        for directory in panels:
            native = directory / 'native'
            records[directory.name] = record = json.loads((native/'record.json').read_text())
            states = native/'states.tsv.gz'
            if sha(states) != record['states_sha256']:
                raise ValueError('state file changed')
            with gzip.open(states, 'rb') as f:
                columns = next(f)
                if header is None:
                    header = columns
                    if not header.startswith(b'locus_id\tgenome_id\tstate\t'):
                        raise ValueError('unexpected TEvoX state columns')
                    writer.write(header)
                elif header != columns:
                    raise ValueError('incompatible headers')
                tag = directory.name.encode() + b'_' if group == 'primates' else b''
                for line in f:
                    writer.write(tag + line)
    return records


def evaluate(root, group, label, tool, method, bootstrap, extra):
    prefix = root/label
    cmd = [sys.executable, str(tool.resolve()), '--states', 'joint.states.tsv.gz',
           '--bootstrap', str(bootstrap), '--seed', '17', '--outgroup', OUTGROUP[group],
           '--output', label]
    if method:
        cmd.extend(['--method', method])
    cmd += extra
    with (root/(label + '.log')).open('w') as log:
        subprocess.run(cmd, cwd=root, stdout=log, stderr=subprocess.STDOUT, check=True)
    report = json.loads(prefix.with_suffix('.tree.json').read_text())
    treefile = prefix.with_suffix('.tree.nwk')
    tree = treefile.read_text().strip() if treefile.is_file() else None
    # Only at this point is the held reference supplied to the scorer.
    stats = score(REFERENCES[group], tree, None if tree else ','.join(report['taxa']))
    stats.update(command=['python3', tool.name, *cmd[2:]], tool_sha256=sha(tool),
                 run=report, scorer_sha256=sha(Path(__file__).with_name('score.py')))
    save(prefix.with_suffix('.score.json'), stats)
    print(label, report['matrix_loci'], report['informative_loci'], tree,
          stats['true_positive'], stats['false_positive'], stats['rf_distance'], flush=True)
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('panels', type=Path, nargs='+')
    p.add_argument('--group', choices=sorted(REFERENCES), required=True)
    p.add_argument('--output', type=Path, required=True, help='new directory')
    p.add_argument('--baseline', type=Path, help='alpha.4 tevox_tree.py')
    p.add_argument('--candidate', type=Path, required=True)
    p.add_argument('--bootstrap', type=int, default=200)
    p.add_argument('--annotated-only', action='store_true')
    args = p.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    records = combine(args.panels, out / 'joint.states.tsv.gz', args.group)
    save(out / 'panels.json', records)
    extra = ['--annotated-only'] if args.annotated_only else []
    old = evaluate(out, args.group, 'jaccard', args.baseline or args.candidate,
                   None if args.baseline else 'jaccard', args.bootstrap, extra)
    new = evaluate(out, args.group, 'quartet', args.candidate, 'quartet', args.bootstrap, extra)
    for field in ('.matrix.tsv', '.excluded.tsv', '.pairs.tsv', '.distances.tsv'):
        if old['run']['output_sha256'][field] != new['run']['output_sha256'][field]:
            raise ValueError(f'non-equivalent outputs for {field}')


if __name__ == '__main__':
    main()

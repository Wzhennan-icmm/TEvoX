#!/usr/bin/env python3
"""Check conditional genotype and coordinate recovery on held-out ingroup assemblies."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median_low
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/'ancient'), str(HERE.parents[2]/'scripts')]
from crossings import consistent, project
from matching import matching
from locate_fixed import oriented
from tevox_locate import decide, distal_reason, stream, table, templates, trace, validate


def observed(baseline):
    with (baseline/'indels/calls.tsv').open() as f:
        records = list(csv.DictReader(f, delimiter='\t'))
    with (baseline/'short/calls.tsv').open() as f:
        records += list(csv.DictReader(f, delimiter='\t'))
    return [row for row in records if row['mask'] == '.']


def legacy(hits, mode):
    if not hits or len({h['source'] for h in hits}) != len(hits):
        return None
    valid = consistent(hits, 1) if mode == 'cross' else matching(
        [dict(h,long=str(h['long'])) for h in hits])
    if valid:
        return dict(hits[0], **{k:median_low(h[k] for h in hits) for k in ('start','end')})
    return None


def trial(genome, panel, path):
    # Neither template input nor expected long allele size includes the held-out genome.
    truth = {r['locus_id']:r for r in panel if r['genome_id'] == genome}
    with TemporaryDirectory() as td:
        masked = Path(td)/'sources.tsv'
        with masked.open('w') as f:
            writer = table(f, list(panel[0]))
            writer.writerows(r for r in panel if r['genome_id'] != genome)
        lookup, lengths = templates([masked])
    old, corrected, new = defaultdict(list), defaultdict(list), defaultdict(list)
    with stream(path) as source:
        for row in csv.reader(source, delimiter='\t'):
            lid, source_id, body = lookup[row[0]]
            if source_id == genome:
                raise ValueError('unexpected self-alignment')
            prev = project(row, lengths[lid])
            if prev:
                old[lid].append(dict(prev,source=source_id))
            fixed = project(oriented(row), lengths[lid]) if row[4] == '-' else prev
            if fixed:
                corrected[lid].append(dict(fixed,source=source_id))
            candidate = trace(row, body, lengths[lid])
            if candidate:
                new[lid].append(dict(candidate,source=source_id,run=1))
    calls = {lid: decide(hits, lambda *_:False)[1] for lid,hits in new.items()}
    checks = validate([path], lookup, 1200, {k:v for k,v in calls.items() if v})
    for lid, target in sorted(truth.items()):
        a, b = int(target['start']), int(target['end'])
        expected = 'F' if b>a else 'J'
        for mode in ('cross','matching','fixed_cross','fixed_matching','local','distal'):
            if mode in {'cross','matching'}:
                call = legacy(old[lid], mode)
            elif mode.startswith('fixed_'):
                call = legacy(corrected[lid], mode[6:])
            else:
                call = calls.get(lid)
                if mode == 'distal' and distal_reason(checks.get(lid, [])) != 'CALLED':
                    call = None
            if not call:
                yield (genome, lid, mode, expected, '?', '.', 'missing')
                continue
            diff = max(abs(call['start']-a),abs(call['end']-b))
            if (call['contig'],call['strand']) != (target['contig'],target['strand']):
                label = 'wrong_placement'
                diff = '.'
            elif call['state'] != expected:
                label = 'wrong_state'
            elif diff > 8:
                label = 'wrong_boundary'
            else:
                label = 'correct'
            yield (genome, lid, mode, expected, call['state'], diff, label)


def run(baseline, alignments, out):
    panel = observed(baseline)
    out.mkdir(parents=True)
    counts = defaultdict(Counter)
    with (out/'calls.tsv').open('x') as f:
        print('genome','locus_id','method','expected','called','max_error_bp','label',sep='\t',file=f)
        for g in sorted({r['genome_id'] for r in panel}):
            for row in trial(g, panel, alignments/(g+'.paf.gz')):
                print(*row, sep='\t',file=f)
                _, lid, mode, truth, _, diff, label = row
                for group in (g,'all'):
                    for state in (truth,'both'):
                        c = counts[group, lid[0], mode, state]
                        c['total'] += 1
                        c[label] += 1
                        if label == 'correct' and diff <= 2:
                            c['within2'] += 1
            f.flush()
    with (out/'summary.tsv').open('x') as f:
        keys = ('total','missing','wrong_placement','wrong_state','wrong_boundary','correct','within2')
        print('genome','panel','method','state',*keys,'precision','recall',sep='\t',file=f)
        for fields, c in sorted(counts.items()):
            answered = c['total']-c['missing']
            print(*fields, *(c[k] for k in keys), c['correct']/answered if answered else '.',
                  c['correct']/c['total'], sep='\t',file=f)


if __name__ == '__main__':
    run(*map(Path, sys.argv[1:]))

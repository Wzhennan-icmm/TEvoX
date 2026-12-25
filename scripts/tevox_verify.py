#!/usr/bin/env python3
"""Audit chain-derived empty calls directly against the named target assembly."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json
from pathlib import Path
import subprocess
import tempfile

import tevox_orthology as orth
from tevox_direct import align, choose, neighborhood, FIELDS, INSET, SPAN, WINDOW

VERSION = '0.5.0-alpha.22'
BLAST = ['-task', 'blastn', '-word_size', '9', '-evalue', '1e-6', '-dust', 'yes',
         '-max_target_seqs', '1000', '-outfmt', '6 '+FIELDS]
MAPPER = '-x asm20 -k11 -w5 -m30 -n3 -s40 -p0.5 -N5 -c --eqx'.split()


def collect(states, probes, target, samples):
    selected = {}
    with gzip.open(probes, 'rt') as f:
        for p in csv.DictReader(f, delimiter='\t'):
            if p['target'] == target and p['kind'] == 'empty':
                key = p['source'], p['member']
                if key in selected or p['strand'] not in ('+', '-'):
                    raise ValueError('duplicate or invalid probe')
                selected[key] = p
    cohort, seen = [], set()
    with gzip.open(states, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if reader.fieldnames != orth.STATE_HEADER:
            raise ValueError('expected tevox-orthology states.tsv.gz')
        for lid, block in groupby(reader, lambda r: r['locus_id']):
            rows = list(block)
            if lid in seen or sorted(r['genome_id'] for r in rows) != sorted(samples):
                raise ValueError(f'{lid}: duplicate or missing rows')
            seen.add(lid)
            c = next(r for r in rows if r['genome_id'] == target)
            if c['state'] != orth.EMPTY or c['claimability_reason'] != 'BILATERAL_CHAIN':
                continue
            matches = []
            for r in rows:
                if (r['state'], r['copy_count'], r['claimable']) != (orth.PRESENT, '1', 'true'):
                    continue
                g, member = r['genome_id'], r['member_ids']
                p = selected.get((g, member))
                if p and all(p[k] == c[k] for k in ('contig','start','end')):
                    matches.append((p['strand'], g, member, r['contig'], r['start'], r['end']))
            if not matches:
                raise ValueError(f'{lid}: no corresponding source in probes table')
            strand, g, member, chrom, a, b = min(matches)
            cohort.append(dict(locus_id=lid, query=f'q{len(cohort)+1}', source=g, member=member,
                               source_contig=chrom, source_start=a, source_end=b, strand=strand,
                               contig=c['contig'], start=c['start'], end=c['end']))
    if not cohort:
        raise ValueError('no chain-derived empty sites for target')
    return cohort


def extract(cohort, genomes, work):
    with (work/'inner.fa').open('wb') as inner, (work/'outer.fa').open('wb') as outer:
        for g in sorted({r['source'] for r in cohort}):
            fasta, bed = genomes[g]
            data = orth.sequences(fasta)
            features = {t.name: t for t in orth.read_bed(bed, g, data)}
            for r in cohort:
                if r['source'] != g:
                    continue
                t = features[r['member']]
                a, b = int(r['source_start']), int(r['source_end'])
                if (r['source_contig'], a, b) != (t.contig, t.start, t.end):
                    raise ValueError('state and BED disagree')
                seq = data[t.contig]
                q = r['query'].encode()
                if a >= WINDOW and b+WINDOW <= len(seq):
                    inner.write(b'>'+q+b'\n'+seq[a-WINDOW:a]+seq[b:b+WINDOW]+b'\n')
                for side, chunk in [('L', seq[max(0,a-INSET-SPAN):max(0,a-INSET)]),
                                    ('R', seq[b+INSET:b+INSET+SPAN])]:
                    r[side+'_bp'] = len(chunk)
                    if chunk:
                        outer.write(b'>'+q+side.encode()+b'\n'+chunk+b'\n')
            del data


def compare(cohort, work, output):
    hits, outer = defaultdict(list), defaultdict(list)
    with (work/'hits.tsv').open() as f:
        for fields in csv.reader(f, delimiter='\t'):
            h = align(fields)
            if h:
                hits[fields[0]].append(h)
    with (work/'outer.paf').open() as f:
        for path in csv.reader(f, delimiter='\t'):
            outer[path[0]].append(path)
    decisions = {}
    with output.open('x', newline='') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        write([*cohort[0], 'hit_contig', 'hit_strand', 'cut', 'bits', 'gaps', 'offset',
               'crossing', 'left', 'right', 'decision'])
        for r in cohort:
            q = r['query']
            detail, shift, call = choose(hits[q], r)
            sides = [neighborhood(r, side, outer[q+side])['status'] for side in 'LR']
            if 'CONFLICT' in sides or call == 'CONFLICT':
                decision = 'CONFLICT'
            elif call != 'MATCH':
                decision = call
            elif abs(shift) > 12:
                decision = 'DISPLACED'
            elif sides != ['MATCH', 'MATCH']:
                decision = 'PARTIAL'
            else:
                decision = 'SUPPORTED'
            write([*r.values(), *detail, shift, call, *sides, decision])
            decisions[r['locus_id']] = decision
    return decisions


def mask(states, output, decisions, target):
    with gzip.open(states, 'rt') as src, gzip.open(output, 'xt', compresslevel=3) as dst:
        dst.write(src.readline())
        for line in src:
            lid, g, _ = line.split('\t', 2)
            if g != target or lid not in decisions or decisions[lid] == 'SUPPORTED':
                dst.write(line)
                continue
            dst.write('\t'.join((lid, g, orth.UNKNOWN, '0', '.', '.', '.', '.',
                                 *orth.AXES[orth.UNKNOWN], 'DIRECT_'+decisions[lid], '1.3.0'))+'\n')


def screen(args, cohort, genomes, out):
    fasta = genomes[args.target][0]
    with tempfile.TemporaryDirectory(dir=out) as temp:
        work = Path(temp)
        extract(cohort, genomes, work)
        with (out/'tools.log').open('w') as log:
            if (work/'inner.fa').stat().st_size:
                # Relative database names avoid splitting a path containing spaces in BLAST.
                subprocess.run([args.makeblastdb, '-in', str(fasta), '-dbtype','nucl','-out','target'],
                               cwd=work, stdout=log, stderr=log, check=True)
                subprocess.run([args.blastn, *BLAST, '-db','target','-query','inner.fa',
                                '-num_threads',str(args.threads),'-out','hits.tsv'],
                               cwd=work, stdout=log, stderr=log, check=True)
            else:
                (work/'hits.tsv').touch()
            with (work/'outer.paf').open('wb') as paf:
                if (work/'outer.fa').stat().st_size:
                    subprocess.run([args.minimap2, *MAPPER, '-t',str(args.threads),
                                    str(fasta), str(work/'outer.fa')], check=True, stdout=paf, stderr=log)
        decisions = compare(cohort, work, out/'audit.tsv')
    return decisions


def run(args):
    genomes = orth.tables(args.manifest, ('fasta','te_annotation'))
    if args.target not in genomes or args.threads < 1:
        raise ValueError('unknown target or invalid thread count')
    states, probes = args.graph/'states.tsv.gz', args.graph/'probes.tsv.gz'
    paths = [args.manifest, states, probes, *(file for row in genomes.values() for file in row)]
    before = {str(p.resolve()): orth.digest(p) for p in paths}
    out = args.output
    out.mkdir(parents=True)
    cohort = collect(states, probes, args.target, genomes)
    decisions = screen(args, cohort, genomes, out)
    mask(states, out/'states.tsv.gz', decisions, args.target)
    if any(orth.digest(Path(k)) != v for k, v in before.items()):
        raise ValueError('input changed during verification')
    report = dict(version=VERSION, target=args.target, counts=Counter(decisions.values()),
                  input_sha256=before, blast=BLAST, minimap2=MAPPER,
                  output_sha256={f.name: orth.digest(f) for f in out.iterdir()})
    (out/'run.json').write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(report['counts'])


def main():
    p = argparse.ArgumentParser(prog='tevox-verify', description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    p.add_argument('--manifest', required=True, type=Path)
    p.add_argument('--graph', type=Path, required=True, help='tevox-orthology output directory')
    p.add_argument('--target', required=True, help='genome ID of the sample to check')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--threads', type=int, default=2)
    for name in ('minimap2','blastn','makeblastdb'):
        p.add_argument('--'+name, default=name)
    args = p.parse_args()
    for name in ('minimap2','blastn','makeblastdb'):
        if '/' in getattr(args, name):
            setattr(args, name, str(Path(getattr(args, name)).resolve()))
    try:
        run(args)
    except (OSError, KeyError, ValueError, IndexError, EOFError, subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__ == '__main__':
    main()

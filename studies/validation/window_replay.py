#!/usr/bin/env python3
"""Replay 42 GIAB and 10 PCR states on authentic assembly windows, offline."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'
EVIDENCE = json.loads((RESULTS / 'evidence-sha256.json').read_text())['files']
PAIRS = {'mouse': ('c57', 'cast'), 'human': ('chm13', 'hg002_mat')}
FILES = {'c57.fa.gz': '26649a', 'cast.fa.gz': '7d3a5d', 'chm13.fa.gz': '6affbd',
         'hg002_mat.fa.gz': 'c7a7ba', 'cast.repeats': 'd1143f', 'hg002_mat.repeats': '97ff01'}
FLANK = 50000


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as fd:
        for chunk in iter(lambda: fd.read(4 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, record):
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')


def check(path, spec):
    if path.stat().st_size != spec['bytes'] or sha(path) != spec['sha256']:
        raise ValueError(f'invalid byte count or SHA-256: {path}')
    return path


def frozen(name):
    return check(RESULTS / name, EVIDENCE[name])


def original(data, name):
    manifest, = (RESULTS / 'sources').glob(FILES[name] + '*.provenance.json')
    record = json.loads(frozen(manifest.relative_to(RESULTS).as_posix()).read_text())
    return check(data / name, record['observed'])


def labels(species):
    if species == 'human':
        with frozen('truth/giab/truth.tsv').open() as fd:
            rows = list(csv.DictReader(fd, delimiter='\t'))
        for row in rows:
            if row['expected_state'] != 'EMPTY_SITE_CONFIRMED':
                raise ValueError('GIAB subset changed')
            row['expected_biological_state'] = 'EMPTY'
    else:
        rows = json.loads(frozen('mouse-pcr-truth-final.json').read_text())['truth']
    if len(rows) != (42 if species == 'human' else 10) or len({r['source_te_id'] for r in rows}) != len(rows):
        raise ValueError('unexpected labels')
    return rows


def fasta(path):
    """Read compressed FASTA in bounded chunks with 0-based offsets."""
    with gzip.open(path, 'rb') as f:
        chrom, offset, pending = None, 0, b''
        for data in iter(lambda: f.read(4 << 20), b''):
            body, pending = (pending + data).rsplit(b'\n', 1)
            for i, part in enumerate(body.split(b'>')):
                if i:
                    header, _, part = part.partition(b'\n')
                    chrom = header.split()[0].decode()
                    offset = 0
                seq = part.translate(None, b'\r\n')
                if seq:
                    yield chrom, offset, seq
                    offset += len(seq)
        if pending:
            yield chrom, offset, pending.strip()


def extract(path, spans):
    grouped = collections.defaultdict(list)
    windows = {}
    for name, (chrom, start, stop) in spans.items():
        if start < 0 or stop <= start:
            raise ValueError(f'invalid window {name}')
        grouped[chrom].append((start, stop, name))
        windows[name] = bytearray()
    for chrom, offset, seq in fasta(path):
        for start, stop, name in grouped.get(chrom, ()):
            if start < offset + len(seq) and stop > offset:
                windows[name].extend(seq[max(0, start-offset):stop-offset])
    for name, (chrom, start, stop) in spans.items():
        if len(windows[name]) != stop-start:
            raise ValueError('missing or truncated interval ' + name)
    return windows


def write_fasta(path, windows):
    with path.open('wb') as out:
        for key, seq in windows.items():
            out.write(b'>' + key.encode() + b'\n')
            for i in range(0, len(seq), 80):
                out.write(seq[i:i+80] + b'\n')


def verify_ref(row, seq, offset):
    if 'giab_variant_id' in row:
        left, right = int(row['sv_start']), int(row['sv_end'])
        if row['mapping_strand'] == '+':
            left -= 1
        else:
            right += 1
        expected = row['ref_sha256']
    else:
        left, right = row['deletion_start'] - 50, row['deletion_end'] + 50
        ref = json.loads(frozen('truth/mouse-reference/' + row['pcr_id'] + '.json').read_text())
        expected = hashlib.sha256(ref['dna'].upper().encode()).hexdigest()
    allele = seq[left-offset:right-offset].upper()
    if row['mapping_strand'] == '-':
        allele = allele.translate(bytes.maketrans(b'ACGT', b'TGCA'))[::-1]
    if hashlib.sha256(allele).hexdigest() != expected:
        raise ValueError('source allele mismatch ' + row['source_te_id'])


def prepare(data, out, species, minimap2):
    source, target = PAIRS[species]
    root = out / species
    root.mkdir(parents=True, exist_ok=False)
    inputs = [original(data, name + '.fa.gz') for name in (source, target)]
    rows = labels(species)
    spans = {r['source_te_id']: (r['chrom'], int(r['te_start']) - FLANK,
                               int(r['te_end']) + FLANK) for r in rows}
    print(species, 'extracting', len(spans), 'query windows', flush=True)
    query = extract(inputs[0], spans)
    write_fasta(root / 'query.fa', query)
    with (root / 'query.bed').open('w') as bed:
        for row in rows:
            key = row['source_te_id']
            verify_ref(row, query[key], spans[key][1])
            bed.write(f'{key}\t{FLANK}\t{len(query[key])-FLANK}\t{key}\n')
    align(root, species, inputs, spans, minimap2, 'asm5')


def historical(data, base, out, species, minimap2):
    source, target = PAIRS[species]
    root = out / species
    root.mkdir(parents=True, exist_ok=False)
    previous = json.loads((base / species / 'prepared.json').read_text())
    for name in ('query.fa', 'query.bed'):
        shutil.copyfile(base / species / name, root / name)
        if sha(root / name) != previous['files'][name]:
            raise ValueError('query inputs changed')
    inputs = [original(data, name + '.fa.gz') for name in (source, target)]
    align(root, species, inputs, previous['source_windows'], minimap2, 'asm10')


def align(root, species, inputs, spans, minimap2, preset):
    options = (['--secondary=no', '-t', '4', '-I6G', '-K250m'] if preset == 'asm10'
               else ['-w', '40', '-I', '8G', '-t', '4'])
    command = [str(minimap2), '-x', preset, '-c', '--eqx', *options,
               str(inputs[1]), str(root / 'query.fa')]
    print(species, 'mapping against entire target', flush=True)
    with (root / 'all.paf').open('wb') as paf, (root / 'minimap2.log').open('wb') as log:
        subprocess.run(command, stdout=paf, stderr=log, check=True)
    if (root / 'minimap2.log').read_text().count('loaded/built the index') != 1:
        raise ValueError('expected one complete minimap2 index')
    save(root / 'prepared.json', dict(source_windows=spans, alleles_verified=len(spans),
         command=command, minimap2_sha256=sha(minimap2),
         files={p.name:sha(p) for p in [*inputs, root/'query.bed', root/'query.fa', root/'all.paf']}))
    print(species, 'aligned', flush=True)


def target_intervals(paf):
    """Merge all target spans plus 5 kb. Keep secondary and supplementary hits."""
    ranges = collections.defaultdict(list)
    lengths = {}
    for fields in paf:
        chrom = fields[5]
        size, start, end = map(int, fields[6:9])
        if lengths.setdefault(chrom, size) != size or not 0 <= start < end <= size:
            raise ValueError('invalid target interval')
        ranges[chrom].append((max(0, start-5000), min(size, end+5000)))
    spans = {}
    for chrom, intervals in sorted(ranges.items()):
        merged = []
        for start, end in sorted(intervals):
            if not merged or merged[-1][1] < start:
                merged.append([start, end])
            else:
                merged[-1][1] = max(end, merged[-1][1])
        for start, end in merged:
            spans[f'{chrom}_{start}_{end}'] = (chrom, start, end)
    return spans, lengths


def parser():
    """Load only the reviewed, hash-pinned parser from the source snapshot."""
    import runpy
    import tarfile
    import tempfile
    name = 'source-preparation/scripts/extract_bigrmsk_fragments.py'
    with tarfile.open(frozen('source-preparation-snapshot.tar.gz'), 'r:gz') as archive:
        source = archive.extractfile(name).read()
    if hashlib.sha256(source).hexdigest() != '3e0dc9f0af2d82ddac11593f3f4955de15d6d8dbdd9d9e5122541122560f7cef':
        raise ValueError('unexpected bigRmsk fragment parser')
    with tempfile.TemporaryDirectory() as directory:
        module = Path(directory) / 'extract_bigrmsk_fragments.py'
        module.write_bytes(source)
        return runpy.run_path(str(module))['parse_source_row']


def human_fragments(path, spans, lengths):
    import pyBigWig
    aliases = json.loads(frozen('sources/88e4183b1c9d-hg002_mat_selection.json').read_text())
    parse = parser()
    with pyBigWig.open(str(path)) as track:
        sizes = track.chroms()
        for key, (chrom, start, end) in spans.items():
            name = aliases['raw_to_selected_id'][chrom]
            if sizes[name] != lengths[chrom]:
                raise ValueError('HG002 repeat chromosome length mismatch')
            for left, right, value in track.entries(name, start, end) or []:
                line = f'{name}\t{left}\t{right}\t{value}'.encode()
                _, fragments = parse(line, sizes, allow_inconsistent_aligned_summary=True)
                for f in fragments:
                    if int(f[6]) > start and int(f[5])-1 < end:
                        yield key, f


def mouse_fragments(path, spans, lengths):
    grouped = collections.defaultdict(list)
    for key, (chrom, start, stop) in spans.items():
        grouped[chrom.encode()].append((key, start, stop))
    with gzip.open(path, 'rb') as fd:
        for row in fd:
            fields = row.split()
            if not fields or not fields[0].isdigit() or fields[4] not in grouped:
                continue
            a, b = int(fields[5])-1, int(fields[6])
            for key, start, end in grouped[fields[4]]:
                if b > start and a < end:
                    if b + int(fields[7].strip(b'()')) != lengths[fields[4].decode()]:
                        raise ValueError('CAST repeat chromosome length mismatch')
                    yield key, fields


def subset(data, out, species):
    source, target = PAIRS[species]
    root = out / species
    mapping = json.loads((root / 'prepared.json').read_text())
    for name in ('query.fa', 'query.bed', 'all.paf'):
        if sha(root / name) != mapping['files'][name]:
            raise ValueError('mapping changed')
    records = [line.split('\t') for line in (root / 'all.paf').read_text().splitlines()]
    spans, lengths = target_intervals(records)
    print(species, 'extracting', len(spans), 'regions for', len(records), 'paths', flush=True)
    windows = extract(original(data, target + '.fa.gz'), spans)
    write_fasta(root / 'target.fa', windows)
    with (root / 'rebased.paf').open('w') as outp:
        for fields in records:
            a, b = int(fields[7]), int(fields[8])
            key, = [name for name, (chrom, start, stop) in spans.items()
                    if chrom == fields[5] and a >= start and b <= stop]
            _, start, stop = spans[key]
            fields[5:9] = [key, str(stop - start), str(a - start), str(b - start)]
            outp.write('\t'.join(fields) + '\n')
    sys.path.insert(0, str(HERE.parent / 'published-genomes-v05'))
    import normalize_annotations as normalization
    annotations = original(data, target + '.repeats')
    fragments = human_fragments if species == 'human' else mouse_fragments
    counts = collections.Counter()
    with (root / 'target.bed').open('w') as bed:
        for key, fields in fragments(annotations, spans, lengths):
            _, start, stop = spans[key]
            a, b = int(fields[5])-1, int(fields[6])
            if a < start or b > stop:
                counts['crosses_crop_edge'] += 1
                continue
            try:
                canonical, _, _ = normalization.classification(fields[10].decode())
            except ValueError as exc:
                counts[str(exc)] += 1
                continue
            strand = '-' if fields[8] == b'C' else fields[8].decode()
            family = '.' if canonical == 'Unknown' else fields[9].decode()
            counts['retained'] += 1
            uid = target + '_fragment_' + str(counts['retained'])
            bed.write(f'{key}\t{a-start}\t{b-start}\t{uid}\t0\t{strand}\t{family}\t{canonical}\n')
    if not counts['retained']:
        raise ValueError('target has no retained TE fragments')
    mapping.update(target_windows=spans, paths=len(records), repeat_fragments=counts,
                   normalization_sha256=sha(Path(normalization.__file__)))
    mapping['files'].update({p.name:sha(p) for p in [annotations, root/'target.fa',
                                                     root/'target.bed', root/'rebased.paf']})
    save(root / 'input.json', mapping)
    print(species, 'target fragments:', counts, flush=True)


def evaluate(species, prefix):
    import giab_empty_truth
    import mouse_pcr_truth
    rows = labels(species)
    if species == 'mouse':
        truth, evaluator = frozen('mouse-pcr-truth-final.json'), mouse_pcr_truth
    else:
        truth, evaluator = frozen('truth/giab/truth.tsv'), giab_empty_truth
    decisions = prefix.with_suffix('.decisions.tsv')
    output = prefix.with_suffix('.evaluation.json')
    evaluator.evaluate(argparse.Namespace(truth=truth, decisions=decisions, output=output))
    metrics = json.loads(output.read_text())
    metrics.pop('records', None)
    if metrics['matched_decisions'] != len(rows):
        raise ValueError('source label missing its decision')
    with decisions.open() as fd:
        calls = {r['source_te_id']: r for r in csv.DictReader(fd, delimiter='\t')
                 if r['source_genome_id'] == PAIRS[species][0]}
    assessed = {}
    confusion = collections.Counter()
    for label in rows:
        key = label['source_te_id']
        call = calls[key]
        expected = label['expected_biological_state']
        state = call['biological_state'] if call['claimable'] == 'true' else 'UNRESOLVED'
        if state == 'EMPTY' and call['legacy_state'] != 'EMPTY_SITE_CONFIRMED':
            raise ValueError('invalid empty-site state')
        confusion[expected + '->' + state] += 1
        assessed[key] = dict(expected=expected, predicted=state, legacy_state=call['legacy_state'],
                             reason=call['decision_code'], claimability=call['claimability_reason'],
                             observations=int(call['observation_count']))
    metrics.update(confusion=confusion, assessed=assessed,
                   correct=sum(x['expected'] == x['predicted'] for x in assessed.values()),
                   callable=sum(x['predicted'] != 'UNRESOLVED' for x in assessed.values()),
                   evaluator_sha256=sha(Path(evaluator.__file__)))
    return metrics


def compare(root, dest, species, baseline, tevox):
    source, target = PAIRS[species]
    inputs = json.loads((root / 'input.json').read_text())
    paths = ['query.fa', 'query.bed', 'target.fa', 'target.bed', 'rebased.paf']
    expected = {name: inputs['files'][name] for name in paths}
    if {name: sha(root / name) for name in paths} != expected:
        raise ValueError('analysis inputs have changed')
    reports = {}
    configs = []
    for mode, exe in [('legacy', baseline), ('v2', tevox)]:
        prefix = dest / (species + '-' + mode)
        command = [str(exe), 'pair', '--genome-a', source, '--fasta-a', str(root / 'query.fa'),
                   '--te-a', str(root / 'query.bed'), '--genome-b', target,
                   '--fasta-b', str(root / 'target.fa'), '--te-b', str(root / 'target.bed'),
                   '--paf', str(root / 'rebased.paf'), '--output', str(prefix)]
        if mode == 'v2':
            command += ['--inference', 'v2']
        with prefix.with_suffix('.log').open('wb') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        marker = prefix.with_suffix('.run.json')
        meta = json.loads(marker.read_text())
        hashes = {Path(f['path']).name: f['sha256'] for f in meta['input_files']}
        config = meta['config']
        if (hashes != expected or config.pop('inference', 'legacy') != mode
                or config.pop('dna_synteny', False)):
            raise ValueError('unexpected inference mode or input')
        configs.append(config)
        reports[mode] = dict(metrics=evaluate(species, prefix), command=command,
                             run_sha256=sha(marker), version=meta['version'])
    if configs[0] != configs[1]:
        raise ValueError('non-equivalent configurations')
    inputs['minimap2_log'] = (root / 'minimap2.log').read_text().splitlines()
    changes = [key for key, state in reports['legacy']['metrics']['assessed'].items()
               if state['predicted'] != reports['v2']['metrics']['assessed'][key]['predicted']]
    return dict(inputs=inputs, runs=reports, changed_calls=changes)


def inference(out, dest, baseline, tevox):
    dest.mkdir(parents=True, exist_ok=False)
    binaries = {str(exe): sha(exe) for exe in [baseline, tevox]}
    experiments = {s: compare(out / s, dest, s, baseline, tevox) for s in PAIRS}
    if binaries != {str(exe): sha(exe) for exe in [baseline, tevox]}:
        raise ValueError('binary changed during evaluation')
    report = {
        'scope': 'SELECTED_EXTERNAL_STATE_WINDOWS_ONLY',
        'assemblies_and_annotations': FILES, 'script_sha256': sha(Path(__file__)),
        'executable_sha256': binaries, 'experiments': experiments,
        'limitations': [
            'All 42 transferable GIAB positive absence labels and 10 selected CAST PCR states retained.',
            'Only source label intervals are annotated, with unknown family and strand. '
            'Target RepeatMasker fragments wholly inside merged hit intervals plus 5 kb are used.',
            'Each TE plus 50 kb on both sides was realigned against the whole target assembly. '
            'Window ends and minimizer parameters can affect mapping and splitting.',
            'These are new restricted pair runs, not the archived complete whole-genome runs. '
            'No genome-wide accuracy, membership calibration or copy-context claim is supported.',
            'GIAB is positive-only. CAST was matched at strain level. C57BL/6NJ source support '
            'comes from its assembly rather than C57BL/6J PCR. Unresolved calls stay in denominators.'
        ]}
    save(dest / 'summary.json', report)


def main():
    p = argparse.ArgumentParser(description=__doc__,
        epilog='Requires pyBigWig. Use the six original, unmodified assembly and repeat files '
               'from results/sources matching the filename prefixes listed in FILES. '
               'The asm10 run reproduces the historical mapping preset on fixed windows. '
               'The asm5 -w 40 run is a sensitivity check.')
    p.add_argument('--data', type=Path, required=True,
                   help='Directory of original downloads named ' + ', '.join(FILES))
    p.add_argument('--output', type=Path, required=True, help='New directory for prepared inputs')
    p.add_argument('--minimap2', type=Path, required=True, help='minimap2 2.30 binary')
    p.add_argument('--baseline', type=Path, required=True, help='Original alpha.2 binary')
    p.add_argument('--tevox', type=Path, required=True, help='Binary supporting --inference v2')
    args = p.parse_args()
    data, out = args.data.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    mm = args.minimap2.resolve(strict=True)
    for species in PAIRS:
        prepare(data, out / 'asm5', species, mm)
        historical(data, out / 'asm5', out / 'asm10', species, mm)
    for preset in ('asm10', 'asm5'):
        for species in PAIRS:
            subset(data, out / preset, species)
        inference(out / preset, out / preset / 'scores',
                  args.baseline.resolve(strict=True), args.tevox.resolve(strict=True))


if __name__ == '__main__':
    main()

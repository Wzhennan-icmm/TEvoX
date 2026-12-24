#!/usr/bin/env python3
"""Project conservative ancestral host blocks on a short haplotype.

Windows are already oriented. Assembly coordinates are zero-based, half-open.
This is a conditional consensus, never an insertion or polarity call.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from tevox_relic import identifier, write

VERSION = '0.5.0-alpha.21'
META = 'locus_id sample group role contig start strand center context'.split()
WINDOWS = META + ['sequence']
ANCHORS = 'locus_id sample arm contig start end strand verified'.split()
FEATURES = META + 'width sha256 ambiguous raw_span linked_span alleles links starts'.split()
ARMS = 'locus_id sample group role left right outer context ambiguous raw_span linked_span usable_span left_bp right_bp'.split()
SUMMARY = ('locus_id level radius called_bp left_bp right_bp left_missing right_missing '
           'blocks longest raw_groups spanning_groups decision').split()
BLOCKS = 'locus_id level start_offset end_offset length'.split()
PROJECTIONS = 'locus_id sample arm start_offset end_offset contig start end strand'.split()
ROLES = {'pivot', 'near', 'external', 'masked'}


def read(path, fields):
    with Path(path).open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        if reader.fieldnames != fields:
            raise ValueError('expected '+' '.join(fields))
        for r in reader:
            if None in r or not all(map(identifier, r.values())):
                raise ValueError('invalid or missing field')
            yield r


def arm(r, hits):
    """Return placement and oriented bounds. Never select one of two hits."""
    trusted = [a for a in hits if a['verified'] == 'RETURN' or
               (a['verified'] == 'MAP' and r['role'] != 'external')]
    if not trusted:
        return ('UNVERIFIED' if hits else 'MISSING'), None
    if len(trusted) != 1:
        return 'MULTIPLE', None
    a = trusted[0]
    if r['contig'] != a['contig']:
        return 'OTHER_CONTIG', None
    lo, hi = (int(a[k])-int(r['start']) for k in ('start', 'end'))
    w, center = int(r['width']), int(r['center'])
    if r['strand'] == '-':
        lo, hi = w-hi, w-lo
    status = []
    if a['strand'] != r['strand']:
        status.append('FLIPPED')
    if (hi > center if a['arm'] == 'left' else lo < center):
        status.append('WRONG_SIDE')
    if a['arm'] == 'outer':
        if abs(lo-center) > 10000:
            status.append('DISTANT')
    elif min(w, hi)-max(0, lo) < 32:
        status.append('DISTANT')
    return ('+'.join(status), None) if status else ('LOCAL', (lo, hi))


def placements(r, hits):
    results = [arm(r, hits.get(side, [])) for side in ('left', 'right', 'outer')]
    if results[1][1] and results[2][1] and results[2][1][0] < results[1][1][1]:
        results[2] = ('OUT_OF_ORDER', None)
    return results


def align(pivot, rows):
    groups = defaultdict(list)
    with TemporaryDirectory() as tmp:
        q, s = Path(tmp)/'q.fa', Path(tmp)/'s.fa'
        q.write_text('>pivot\n'+pivot['sequence']+'\n')
        s.write_text(''.join('>s%d\n%s\n' % (i, r['sequence']) for i, r in enumerate(rows)))
        cmd = ['blastn', '-task', 'blastn', '-query', str(q), '-subject', str(s),
               '-word_size', '7', '-dust', 'yes', '-reward', '1', '-penalty', '-1',
               '-gapopen', '3', '-gapextend', '2', '-evalue', '1e-7',
               '-max_target_seqs', str(max(100, len(rows))),
               '-outfmt', '6 sseqid qstart sstart send length pident qseq sseq']
        for line in subprocess.check_output(cmd, text=True).splitlines():
            name, x, y, end, n, identity, a, b = line.split()
            if int(n) >= 100 and float(identity) >= 65:
                groups[int(name[1:])].append((int(x)-1, int(y)-1, int(y)<int(end), a, b))
    return groups


def project(hsps, cut, radius, bounds, seq):
    """Keep only unique projections in both directions, with arm-linked HSPs."""
    forward, reverse = defaultdict(set), defaultdict(set)
    eligible, spans, adjacent = set(), [], set()
    for x, y, plus, a, b in hsps:
        coords = {}
        for u, v in zip(a, b):
            if u in 'ACGT' and v in 'ACGT':
                forward[x].add((y, plus))
                reverse[y].add((x, plus))
                if plus:
                    coords[x] = y
            x += u != '-'
            y += (1 if plus else -1) * (v != '-')
        if not coords:
            continue
        sides = [bool(bound and sum(bound[0] <= t < bound[1] for t in coords.values()) >= 32)
                 for bound in bounds[:2]]
        eligible.update((i, j) for i, j in coords.items() if sides[int(i >= cut)])
        adjacent.update((i, j) for i, j in coords.items() if coords.get(i-1, -2)+1 == j)
        first = coords.get(cut-12, -1)
        if first >= 0 and all(coords.get(i) == first+i-cut+12 for i in range(cut-12, cut+12)):
            spans.append(all(sides))
    mapped, ambiguous = {}, 0
    for i in range(cut-radius, cut+radius):
        points = forward.get(i, set())
        if not points:
            continue
        j, plus = next(iter(points))
        if len(points) != 1 or len(reverse[j]) != 1:
            ambiguous += 1
        elif plus:
            mapped[i] = j
    span = bool(spans) and all(i in mapped for i in range(cut-12, cut+12))
    linked = {i: j for i, j in mapped.items() if (i, j) in eligible}
    calls, edges, starts = [], [], []
    for i in range(cut-radius, cut+radius):
        calls.append(seq[linked[i]] if i in linked else '.')
        edge = (i in linked and linked.get(i-1, -2)+1 == linked[i]
                and (i, linked[i]) in adjacent)
        edges.append('1' if edge else '0')
        if i in linked and not edge:
            starts.append(str(linked[i]))
    return ambiguous, int(span), int(span and any(spans)), calls, ''.join(edges), ','.join(starts) or '-'


def projections(r):
    # Report the physical segments as separate arms even if the sample spans the cut.
    positions = [] if r['starts'] == '-' else list(map(int, r['starts'].split(',')))
    width, start = int(r['width']), int(r['start'])
    cut = len(r['links'])//2
    i = n = 0
    while i < cut*2:
        if r['links'][i] != '0':
            raise ValueError('invalid projection link')
        if r['alleles'][i] == '.':
            i += 1
            continue
        j = i+1
        while j < cut*2 and r['links'][j] == '1':
            if r['alleles'][j] == '.':
                raise ValueError('edge over missing allele')
            j += 1
        if n >= len(positions) or not 0 <= positions[n] <= width-(j-i):
            raise ValueError('invalid projection range')
        for lo, hi, side in ((i, min(j, cut), 'left'), (max(i, cut), j, 'right')):
            if hi <= lo:
                continue
            a, b = positions[n]+lo-i, positions[n]+hi-i
            if r['strand'] == '-':
                a, b = width-b, width-a
            yield [r['locus_id'], r['sample'], side, lo-cut, hi-cut, r['contig'],
                   start+a, start+b, r['strand']]
        n += 1
        i = j
    if n != len(positions):
        raise ValueError('extra projection starts')


def features(rows, hits, radius):
    pivot, = [r for r in rows if r['role'] == 'pivot']
    cut = int(pivot['center'])
    if min(cut, len(pivot['sequence'])-cut) < radius or radius < 12:
        raise ValueError('radius must fit the pivot and be at least 12')
    hsps = align(pivot, rows)
    # A fresh anonymous alphabet per column preserves equality only.
    codebook = [{} for i in range(radius*2)]
    for n, r in enumerate(rows):
        seq = r.pop('sequence')
        r.update(width=str(len(seq)), sha256=hashlib.sha256(seq.encode()).hexdigest())
        bounds = [a[1] for a in placements(r, hits[r['sample']])]
        count, raw, span, calls, links, starts = project(hsps[n], cut, radius, bounds, seq)
        codes = ''.join('.' if c == '.' else book.setdefault(c, str(len(book)))
                        for c, book in zip(calls, codebook))
        r.update(ambiguous=count, raw_span=raw, linked_span=span, alleles=codes, links=links, starts=starts)
    return [{code: c for c, code in book.items()} for book in codebook]


def resolved(rows, i):
    """Within-group conflict is unknown. Missing data cast no vote."""
    by_group = defaultdict(set)
    for r in rows:
        allele = r['alleles'][i]
        if allele != '.':
            by_group[r['group']].add(allele)
    return {group: next(iter(v)) for group, v in by_group.items() if len(v) == 1}


def reconstruct(key, level, rows, live, summaries, blocks, fasta, strict=True):
    near = [r for r in rows if r['role'] in ('pivot', 'near')]
    donors = near if level == 'near' else [r for r in rows if r['role'] == 'external']
    width = len(rows[0]['alleles'])
    cut = width//2
    raw = {r['group'] for r in donors if int(r['raw_span'])}
    spans = {r['group'] for r in donors if r['usable']}
    calls, joins, previous = [], [], {}
    for i in range(width):
        current = resolved(donors, i)
        v = Counter(current.values())
        code, n = v.most_common(1)[0] if v else ('.', 0)
        if n < 2 or n*3 < sum(v.values())*2 or code not in resolved(near, i).values():
            code = '.'
        calls.append(code)
        linked = set()
        for r in donors:
            if r['links'][i] != '1' or (i == cut and not r['usable']):
                continue
            group = r['group']
            # Both observed alleles must occur on this very molecule. A group
            # with discordant copies at either endpoint cannot support the edge.
            if strict and (not i or previous.get(group) != calls[i-1] or
                           current.get(group) != code or
                           r['alleles'][i-1:i+1] != calls[i-1]+code):
                continue
            linked.add(group)
        joins.append(len(linked) >= 2)
        previous = current
    lengths = []
    i = 0
    while i < width:
        if calls[i] == '.':
            i += 1
            continue
        j = i+1
        while j < width and calls[j] != '.' and joins[j]:
            j += 1
        lengths.append(j-i)
        blocks.append([key, level, i-cut, j-cut, j-i])
        if live:
            seq = ''.join(live[t][calls[t]] for t in range(i, j))
            fasta.append('>%s|%s|%d..%d\n%s\n' % (key, level, i-cut, j-cut, seq))
        i = j
    left, right = ''.join(calls[:cut]), ''.join(calls[cut:])
    spanned = joins[cut] and '.' not in calls[cut-1:cut+1]
    summaries.append([key, level, cut, sum(lengths), cut-left.count('.'), cut-right.count('.'),
                      cut-len(left.rstrip('.')), cut-len(right.lstrip('.')), len(lengths),
                      max(lengths, default=0), len(raw), len(spans),
                      'CONDITIONAL_SPAN' if spanned else 'SPLIT' if lengths else 'UNKNOWN'])


def run(windows, anchors, output, radius=900, replay=None):
    output = Path(output)
    if replay:
        anchors = Path(replay)/'anchors.tsv'
        windows = Path(replay)/'features.tsv'
    loci, seen, roles = defaultdict(list), set(), {}
    for r in read(windows, FEATURES if replay else WINDOWS):
        k, sample, role = r['locus_id'], r['sample'], r['role']
        panel = 'near' if role == 'pivot' else role
        if ((k, sample) in seen or r['strand'] not in ('+', '-') or int(r['start']) < 0
                or role not in ROLES or r['context'] not in ('PASS', 'FAIL', 'OPEN')
                or roles.setdefault((k, r['group']), panel) != panel):
            raise ValueError('duplicate or invalid sample, metadata or group')
        if replay:
            if (set(r['alleles'])-set('0123.') or set(r['links'])-set('01') or
                    len(r['alleles']) != len(r['links']) or len(r['links']) % 2 or
                    len(r['links']) < 24 or r['linked_span'] not in ('0', '1') or
                    r['raw_span'] not in ('0', '1') or r['linked_span'] > r['raw_span']):
                raise ValueError('invalid projection')
        else:
            r['sequence'] = r['sequence'].upper()
            if set(r['sequence'])-set('ACGTN'):
                raise ValueError('invalid sequence')
        if not 0 < int(r['center']) < (int(r['width']) if replay else len(r['sequence'])):
            raise ValueError('invalid center')
        loci[k].append(r)
        seen.add((k, sample))
    if not seen:
        raise ValueError('empty windows')
    geometry = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    anchors = list(read(anchors, ANCHORS))
    for a in anchors:
        k, sample = a['locus_id'], a['sample']
        if ((k, sample) not in seen or a['strand'] not in ('+', '-') or
                a['arm'] not in ('left', 'right', 'outer') or
                a['verified'] not in ('RETURN', 'MAP', 'FAIL') or
                not 0 <= int(a['start']) < int(a['end'])):
            raise ValueError('invalid anchor')
        geometry[k][sample][a['arm']].append(a)
    arms, summaries, blocks, fasta, segments, sensitivity = [], [], [], [], [], []
    for k, rows in loci.items():
        if sum(r['role'] == 'pivot' for r in rows) != 1:
            raise ValueError('one pivot required per locus')
        live = None if replay else features(rows, geometry[k], radius)
        if len({len(r['alleles']) for r in rows}) != 1:
            raise ValueError('inconsistent widths')
        for r in rows:
            segments.extend(projections(r))
            status = [v[0] for v in placements(r, geometry[k][r['sample']])]
            mid = len(r['alleles'])//2
            if ((status[0] != 'LOCAL' and r['alleles'][:mid].strip('.')) or
                    (status[1] != 'LOCAL' and r['alleles'][mid:].strip('.')) or
                    (int(r['linked_span']) and r['links'][mid-11:mid+12] != '1'*23)):
                raise ValueError('projection inconsistent with anchor or span')
            r['usable'] = (r['role'] != 'masked' and r['context'] != 'FAIL' and
                           all(s == 'LOCAL' for s in status) and int(r['linked_span']))
            arms.append([k, r['sample'], r['group'], r['role'], *status, r['context'],
                         r['ambiguous'], r['raw_span'], r['linked_span'], int(r['usable']),
                         mid-r['alleles'][:mid].count('.'), mid-r['alleles'][mid:].count('.')])
        for level in ('near', 'deep'):
            reconstruct(k, level, rows, live, summaries, blocks, fasta)
            reconstruct(k, level, rows, None, sensitivity, [], [], strict=False)
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError('output directory must be empty')
    write(output/'sensitivity.tsv', SUMMARY, sensitivity)
    write(output/'projections.tsv', PROJECTIONS, segments)
    write(output/'anchors.tsv', ANCHORS, ([a[f] for f in ANCHORS] for a in anchors))
    write(output/'features.tsv', FEATURES,
          ([r[f] for f in FEATURES] for rows in loci.values() for r in rows))
    for name, fields, data in [('arms', ARMS, arms), ('summary', SUMMARY, summaries),
                               ('blocks', BLOCKS, blocks)]:
        write(output/(name+'.tsv'), fields, data)
    if not replay:
        (output/'blocks.fa').write_text(''.join(fasta))


def main():
    parser = argparse.ArgumentParser(prog='tevox-structural', description=__doc__)
    parser.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    parser.add_argument('--windows', type=Path)
    parser.add_argument('--anchors', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--radius', type=int)
    parser.add_argument('--replay', type=Path)
    a = parser.parse_args()
    if ((a.replay and (a.windows or a.anchors or a.radius is not None)) or
            (not a.replay and not (a.windows and a.anchors))):
        parser.error('supply --windows and --anchors, or --replay')
    try:
        run(a.windows, a.anchors, a.output, a.radius if a.radius is not None else 900, a.replay)
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        parser.error(str(e))


if __name__ == '__main__':
    main()

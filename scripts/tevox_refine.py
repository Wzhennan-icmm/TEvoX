#!/usr/bin/env python3
"""Recheck bilateral junctions and export informative, family-traceable TE characters."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby, combinations
import json
from pathlib import Path

from tevox_anchors import proposal_table
from tevox_junctions import diverse, locate, flank, INVALID, FLANK
import tevox_orthology as orth

VERSION = '0.5.0-alpha.18'
PRESENT, PROJECTED, EMPTY = orth.PRESENT, orth.PROJECTED, orth.EMPTY
PERMITTED = {'NO_SPANNING_ALIGNMENT', 'BIOLOGICAL_EVIDENCE_INSUFFICIENT'}
RC = bytes.maketrans(b'ACGT', b'TGCA')


def reverse(seq):
    return seq.translate(RC)[::-1]


def rows(path, required):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8-sig', newline='') as f:
        table = csv.DictReader(f, delimiter='\t')
        columns = table.fieldnames or []
        if len(set(columns)) != len(columns) or not set(required) <= set(columns):
            raise ValueError(f'invalid header in {path}')
        for r in table:
            if None in r or None in r.values():
                raise ValueError(f'invalid row in {path}')
            yield r


def metadata(path, features):
    pieces = defaultdict(list)
    for r in rows(path, 'genome_id member_id merged_id contig start end family strand '
                  'group_size consensus_start consensus_end'.split()):
        key = r['genome_id'], r['merged_id']
        pieces[key].append(r)
    if pieces.keys() != features.keys():
        raise ValueError('fragment map and BED feature lists disagree')
    result = {}
    for key, group in pieces.items():
        te = features[key]
        if (any((r['contig'], r['family'], r['strand'], int(r['group_size'])) !=
                (te.contig, te.family, te.strand, len(group)) for r in group)
                or min(int(r['start']) for r in group) != te.start
                or max(int(r['end']) for r in group) != te.end):
            raise ValueError(f'inconsistent membership for {key}')
        span = None
        if all(r['consensus_start'] != '.' and r['consensus_end'] != '.' for r in group):
            span = min(int(r['consensus_start']) for r in group), max(int(r['consensus_end']) for r in group)
        result[key] = (span, [r['member_id'] for r in group])
    return result


def usable(body):
    """Reject short or tandem-rich annotations even if the labels agree."""
    if not 40 <= len(body) <= 10000 or not diverse(body):
        return False
    kmers = {body[i:i+7] for i in range(len(body)-6)}
    return len(kmers) >= .60*(len(body)-6)


def compatible(a, b):
    return (a and b and min(a[1], b[1])-max(a[0], b[0]) >=
            .50*max(a[1]-a[0], b[1]-b[0]) > 0)


def body_match(body, other):
    if (not .70*len(body) <= len(other) <= 1.30*len(body)
            or INVALID.search(other)):
        return False
    return orth.edit_distance(body, other) <= .35*max(len(body), len(other))


def discover_body(source, a, b, target, x, y):
    """Unannotated presence requires two anchored flanks and end-to-end body fit."""
    if a < FLANK or b+FLANK > len(source):
        return
    lq, rq = source[a-FLANK:a], source[b:b+FLANK]
    if not diverse(lq) or not diverse(rq):
        return
    l, _ = flank(lq, target, x)
    if not l or abs(l[0]-x) > 125:
        return
    r, _ = flank(rq[::-1], target[::-1], len(target)-y)
    if not r:
        return
    u, v = l[0], len(target)-r[0]
    if abs(v-y) <= 125 and u < v and body_match(source[a:b], target[u:v]):
        return u, v


def seek(te, source, target, start, end, sense, want_empty):
    """Try the chain orientation, or both for unoriented graph coordinates."""
    lo, hi = max(0, min(start, end)-1000), min(len(target), max(start, end)+1000)
    if start < 0 or end < 0 or max(start, end) > len(target):
        return None, 'OFF_CONTIG'
    result, reasons = [], []
    for sign in ('+', '-') if sense == '.' else (sense,):
        region = target[lo:hi]
        a, b = start-lo, end-lo
        if sign == '-':
            region = reverse(region)
            a, b = hi-end, hi-start
        if want_empty:
            found = locate(source, te.start, te.end, region, (a+b)//2)
            reasons.append(found.reason)
            if found.cut < 0:
                continue
            u = v = found.cut
        else:
            hit = discover_body(source, te.start, te.end, region, a, b)
            if not hit:
                continue
            u, v = hit
        result.append((lo+u, lo+v) if sign == '+' else (hi-v, hi-u))
    if len(result) != 1:
        return None, 'ORIENTATION_TIE' if result else ','.join(reasons) or 'BODY_FAILED'
    return result[0], 'JOIN' if want_empty else 'BODY'


def graph_blocks(path, names, features):
    seen, used = set(), set()
    for lid, group in groupby(rows(path, orth.STATE_HEADER), lambda r: r['locus_id']):
        block = list(group)
        if (not lid or lid in seen or sorted(r['genome_id'] for r in block) != names
                or any(r['schema_version'] != '1.3.0' for r in block)):
            raise ValueError(f'invalid graph block {lid}')
        seen.add(lid)
        for r in block:
            n = int(r['copy_count'])
            if not n and r['member_ids'] == '.':
                continue
            values = [r[k].split(',') for k in ('member_ids', 'contig', 'start', 'end')]
            if n <= 0 or not all(len(col) == n for col in values):
                raise ValueError(f'{lid}: inconsistent copy count')
            for member, chrom, a, b in zip(*values):
                key = r['genome_id'], member
                te = features.get(key)
                if key in used or te is None or (chrom, int(a), int(b)) != (te.contig, te.start, te.end):
                    raise ValueError(f'{lid}: BED/graph mismatch for {key}')
                used.add(key)
        yield lid, block
    if used != features.keys():
        raise ValueError('incomplete graph')


def prepare(manifest, members, proposals):
    genomes = orth.tables(manifest, ('fasta', 'te_annotation'))
    seqs = {name: {c: bytes(s) for c, s in orth.sequences(fasta).items()}
            for name, (fasta, _) in genomes.items()}
    features, tracks = {}, defaultdict(list)
    for name, (_, bed) in genomes.items():
        for te in orth.read_bed(bed, name, seqs[name]):
            features[name, te.name] = te
            tracks[name, te.contig].append(te)
    index = {key: orth.IntervalIndex(v) for key, v in tracks.items()}
    pieces = metadata(members, features)
    anchors = defaultdict(dict)
    for r in rows(proposals, 'source member target contig start end strand'.split()):
        src = r['source'], r['member']
        g = r['target']
        if (src not in features or g not in genomes or g in anchors[src]
                or g == src[0] or r['strand'] not in ('+', '-')):
            raise ValueError('bad chain proposal')
        anchors[src][g] = r['contig'], int(r['start']), int(r['end']), r['strand']
    return seqs, features, index, pieces, anchors


def proposals_for(row, keys, anchors):
    if row['state'] in (EMPTY, PROJECTED):
        if row['claimable'] != 'true':
            return
    elif row['state'] != orth.UNKNOWN or row['claimability_reason'] not in PERMITTED:
        return
    g = row['genome_id']
    for key in keys:
        chain = anchors.get(key, {}).get(g)
        if chain:
            yield key, chain, 'chain'
        if row['contig'] != '.':
            path = row['contig'], int(row['start']), int(row['end']), '.'
            if not chain or path[:3] != chain[:3]:
                yield key, path, 'graph'


def evaluate(lid, block, context, excluded, log):
    seqs, features, index, pieces, anchors = context
    keys = [(r['genome_id'], r['member_ids']) for r in block
            if r['state'] == PRESENT and r['claimable'] == 'true' and r['copy_count'] == '1']
    if not keys or sum(int(r['copy_count']) for r in block) != len(keys):
        return 'UNSAFE_MEMBERS'
    families = {features[k].family for k in keys}
    if any(f.upper() in excluded for f in families):
        return 'EXCLUDED_FAMILY'
    if len(families) != 1 or families & {'?', '.', 'Unknown'}:
        return 'FAMILY_AMBIGUOUS'
    direct = {k[0] for k in keys}
    requests = []
    for r in block:
        if r['genome_id'] in direct:
            continue
        for key, (c, a, b, sign), method in proposals_for(r, keys, anchors):
            te = features[key]
            n = te.end-te.start
            if r['state'] != PROJECTED and -240 <= b-a <= .55*n+15:
                requests.append((r, key, (c, a, b, sign), method, True))
            if r['state'] != EMPTY and .50*n-15 <= b-a <= 1.5*n+15:
                requests.append((r, key, (c, a, b, sign), method, False))
    if not any(q[-1] for q in requests):
        return 'NO_EMPTY_CANDIDATE'
    if len(direct) == 1 and not any(not q[-1] for q in requests):
        return 'SINGLETON'
    if any(not compatible(pieces[u][0], pieces[v][0]) for u, v in combinations(keys, 2)):
        return 'CONSENSUS_DISAGREEMENT'
    positions, members = {}, []
    for key in keys:
        te = features[key]
        if not usable(seqs[key[0]][te.contig][te.start:te.end]):
            return 'BODY_QUALITY'
        positions[key[0]] = ('1', te.contig, te.start, te.end)
        members.extend(key[0]+'/'+m for m in pieces[key][1])
    votes, changes = defaultdict(set), set()
    for empty in (True, False):
        for r, key, (c, a, b, sign), method, test_empty in requests:
            if empty != test_empty:
                continue
            g = r['genome_id']
            if c not in seqs[g]:
                continue
            te = features[key]
            src, dst = seqs[key[0]][te.contig], seqs[g][c]
            hit, reason = seek(te, src, dst, a, b, sign, empty)
            if hit:
                u, v = hit
                idx = index.get((g, c))
                if idx and idx.query(u-1 if empty else u, v+1 if empty else v):
                    hit, reason = None, 'INTERVENING_ANNOTATION'
                else:
                    votes[g].add(('0' if empty else '1', c, u, v))
            log((lid, *key, g, method, c, a, b, sign, '0' if empty else '1',
                 *(hit or ('.', '.')), reason))
        if not votes:
            return 'NO_CONFIRMED_EMPTY'
    baseline = {r['genome_id']: r['state'] for r in block}
    for g, placements in votes.items():
        if len({v[:2] for v in placements}) > 1 or any(
                max(v[i] for v in placements)-min(v[i] for v in placements) > 12 for i in (2,3)):
            continue
        ordered = sorted(placements)
        positions[g] = ordered[len(ordered)//2]
        if baseline[g] not in (EMPTY, PROJECTED):
            changes.add(g)
    calls = Counter(p[0] for p in positions.values())
    if not calls['0'] or calls['1'] < 2:
        return 'UNINFORMATIVE'
    return positions, sorted(members), sorted(families), changes


def analyze(args, proposals):
    out = args.output
    context = prepare(args.manifest, args.members, proposals)
    names = sorted(context[0])
    stages, passed, placements = Counter(), {}, {}
    excluded = {f.upper() for f in args.exclude_family}
    with gzip.open(out/'audit.tsv.gz', 'wt', newline='') as stream:
        log = csv.writer(stream, delimiter='\t', lineterminator='\n').writerow
        log('locus_id source member target method contig start end strand test new_start new_end result'.split())
        for lid, block in graph_blocks(args.states, names, context[1]):
            value = evaluate(lid, block, context, excluded, log)
            if isinstance(value, str):
                stages[value] += 1
                continue
            passed[lid] = value
            for g, (state, c, a, b) in value[0].items():
                placements[lid, g] = (state, '.', c, a, b)
    blocked = {lid for lid, g in orth.collisions(placements)}
    stages['NEARBY_COMPETITOR'] = len(blocked)
    groups = Counter()
    with (out/'evidence.tsv').open('x', newline='') as evidence, \
            (out/'states.tsv').open('x', newline='') as table:
        write = csv.writer(evidence, delimiter='\t', lineterminator='\n').writerow
        save = csv.writer(table, delimiter='\t', lineterminator='\n').writerow
        write(['locus_id', *names, 'new_calls', 'families', 'original_members', 'positions'])
        save(['locus_id','genome_id','state'])
        for lid, (cells, members, families, changes) in passed.items():
            if lid in blocked:
                continue
            stages['INFORMATIVE'] += 1
            groups.update(families)
            pattern, coords = [], []
            for g in names:
                code = '?'
                state = orth.UNKNOWN
                if g in cells:
                    code, c, a, b = cells[g]
                    coords.append(f'{g}/{c}:{a}-{b}')
                    state = EMPTY if code == '0' else (PRESENT if any(m.startswith(g+'/') for m in members)
                                                       else PROJECTED)
                pattern.append(code)
                save([lid, g, state])
            write([lid, *pattern, ','.join(sorted(changes)) or '.', ','.join(families),
                   ','.join(members), ','.join(coords)])
    return dict(version=VERSION, genomes=names, excluded=sorted(excluded), counts=stages, families=groups)


def main():
    p = argparse.ArgumentParser(description=__doc__, prog='tevox-refine')
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    for option in ('manifest', 'states', 'chains', 'members', 'output'):
        p.add_argument('--'+option, type=Path, required=True)
    p.add_argument('--exclude-family', action='append', default=[], help='exclude whole loci, repeatable')
    args = p.parse_args()
    try:
        args.output.mkdir(parents=True)
        paths = [args.manifest, args.members, args.states, args.chains]
        for manifest, columns in [(args.manifest, ('fasta','te_annotation')), (args.chains, ('path',))]:
            paths.extend(x for row in orth.tables(manifest, columns).values() for x in row)
        before = {str(x.resolve()): orth.digest(x) for x in paths}
        proposals = args.output/'proposals.tsv.gz'
        proposal_table(args.manifest, args.chains, proposals)
        stats = analyze(args, proposals)
        if any(orth.digest(Path(f)) != h for f, h in before.items()):
            raise ValueError('inputs changed during inference')
        stats['input_sha256'] = before
        stats['output_sha256'] = {x.name: orth.digest(x) for x in args.output.iterdir()}
        (args.output/'run.json').write_text(json.dumps(stats, indent=2, sort_keys=True)+'\n')
        print(stats['counts'])
    except (OSError, ValueError, KeyError, IndexError, EOFError) as e:
        p.error(str(e))


if __name__ == '__main__':
    main()

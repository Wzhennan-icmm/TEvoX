"""Bilateral position proposals. No tree information or absence calls."""
import csv
import gzip
from collections import Counter

import tevox_orthology as ortho
from tevox_chains import ChainMap


def window(te, chain, size):
    """Express unambiguous bases on both sides in reference direction."""
    c, a, b = te.contig, te.start, te.end
    left = chain.to_ref(c, max(0, a-750), a)
    right = chain.to_ref(c, b, min(b+750, size))
    if not left or not right:
        return
    pivot = left[-1]
    if pivot.chain != right[0].chain:
        return
    reverse = pivot.strand == '-'
    if reverse:
        left, right, a, b = right[::-1], left[::-1], -b, -a

    def flank(blocks):
        return [(x.lo, x.hi, (-x.end if reverse else x.start)-x.lo)
                for x in blocks if x.chain == pivot.chain]
    left, right = flank(left), flank(right)
    if (left[-1][1] > right[0][0] or a-left[-1][1]-left[-1][2] > 180
            or right[0][0]+right[0][2]-b > 180):
        return
    for blocks in (left, right):
        if sum(y-x for x, y, _ in blocks) < 45 or blocks[-1][1]-blocks[0][0] > 5000:
            return
    return pivot.contig, pivot.strand, a, b, left, right


def project(win, chain):
    ref, ss, a, b, left, right = win
    def span(blocks):
        hits = chain.from_ref(ref, blocks[0][0], blocks[-1][1])
        return ortho.compose(blocks, hits)
    l = span(left)
    if not l:
        return
    r = span(right)
    if not r or l[-1][-1].chain != r[0][-1].chain:
        return
    hit = l[-1][-1]
    dl, dr = a-l[-1][1], r[0][0]-b
    if max(dl, dr) > 180 or min(dl, dr) < 0:
        return
    u, v = l[-1][3], r[0][2]
    if not u <= v <= u+2*(b-a)+600:
        return
    support = [sum(p[1]-p[0] for p in side if p[-1].chain == hit.chain) for side in (l, r)]
    if min(support) < 45:
        return
    x, y = u+dl, v-dr
    if hit.strand == '-':
        x, y = -y, -x
    return (hit.contig, x, y, '+' if ss == hit.strand else '-', *support, dl, dr)


def proposal_table(manifest, chains, output):
    genomes = ortho.tables(manifest, ('fasta', 'te_annotation'))
    paths = ortho.tables(chains, ('path',))
    if set(paths) != set(genomes):
        raise ValueError('genome/chain mismatch')
    indexes, sizes = {}, {}
    for name in sorted(paths):
        chain = indexes[name] = ChainMap(paths[name][0], distinct_records=True)
        for c, n in chain.ref_sizes.items():
            if sizes.setdefault(c, n) != n:
                raise ValueError('inconsistent reference size')
    with gzip.open(output, 'xt', compresslevel=3, newline='') as stream:
        write = csv.writer(stream, delimiter='\t', lineterminator='\n').writerow
        write('source member target contig start end strand upstream downstream left_inset right_inset'.split())
        for g in sorted(genomes):
            data = ortho.sequences(genomes[g][0])
            chain = indexes[g]
            if not (chain.sample_sizes.keys() & data.keys()) or any(
                    len(data[c]) != n for c, n in chain.sample_sizes.items() if c in data):
                raise ValueError(f'chain and FASTA disagree for {g}')
            emitted = Counter()
            for te in ortho.read_bed(genomes[g][1], g, data):
                if not 40 <= te.end-te.start <= 10000:
                    continue
                win = window(te, chain, len(data[te.contig]))
                if win:
                    for target, index in indexes.items():
                        if target == g:
                            continue
                        hit = project(win, index)
                        if hit:
                            emitted[target] += 1
                            write((g, te.name, target, *hit))
            print(g, dict(emitted), flush=True)
            del data

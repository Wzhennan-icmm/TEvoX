"""Trace a junction-spanning BLAST HSP and test distant genomic placement."""
import re

INSET, SPAN = 500, 4500
FIELDS = 'qseqid sseqid qstart qend sstart send bitscore evalue qseq sseq'
WINDOW = 400


def align(fields):
    """Trace the query join through both gapped HSP strings."""
    q, chrom, a, b, u, v, bit, ev, query, subject = fields
    a, b, u, v = map(int, (a, b, u, v))
    if a > WINDOW-49 or b < WINDOW+50 or float(ev) > 1e-6:
        return
    strand = '+' if u <= v else '-'
    sign = 1 if strand == '+' else -1
    i, j = a-1, u-1 if sign == 1 else u
    paired, matches, cuts, gaps = [0,0], [0,0], [], 0
    if len(query) != len(subject):
        raise ValueError('inconsistent gapped HSP')
    for x, y in zip(query.upper(), subject.upper()):
        if i == WINDOW:
            cuts.append(j)
        if WINDOW-60 <= i < WINDOW+60:
            side = int(i >= WINDOW)
            if y not in 'ACGT-' or x not in 'ACGT-':
                return
            if x != '-' and y != '-':
                paired[side] += 1
                matches[side] += x == y
            elif WINDOW-24 <= i <= WINDOW+24:
                gaps += 1
        i += x != '-'
        if y != '-':
            j += sign
    if i != b or j != (v if sign == 1 else v-1):
        raise ValueError('bad BLAST coordinates')
    if (min(paired) < 40 or any(n < .60*d for n,d in zip(matches,paired))
            or gaps > 12 or max(cuts)-min(cuts) > 6):
        return
    return float(bit), chrom, strand, (max(cuts)+min(cuts))//2, gaps


def neighborhood(r, side, alignments):
    """Choose a unique longest qualified primary before reading prediction geometry."""
    primary = [p for p in alignments if "tp:A:P" in p[12:]]
    result = dict(primaries=len(primary), status="MISSING", reason="NO_PRIMARY",
                  mapq=".", paired=".", clip=".", contig=".", strand=".", start=".", end=".",
                  pos=".", error=".", expected_side=".")
    qualified = []
    for p in primary:
        if int(p[1]) != int(r[side+"_bp"]) or p[4] not in ("+", "-"):
            raise ValueError(f"invalid alignment {p[0]}")
        if not 20 <= int(p[11]) < 255:
            continue
        cg, = [v[5:] for v in p[12:] if v.startswith("cg:Z:")]
        if not re.fullmatch(r"(?:[1-9][0-9]*[=XID])+", cg):
            raise ValueError(f"expected EQX path for {p[0]}")
        paired = sum(int(n) for n in re.findall(r"([0-9]+)[=X]", cg))
        if paired >= 200:
            qualified.append((paired, p))
    if not qualified:
        if primary:
            result["reason"] = "NO_QUALIFIED_PRIMARY"
        return result
    qualified.sort(key=lambda item: -item[0])
    pairs, p = qualified[0]
    if len(qualified) > 1 and qualified[1][0] == pairs:
        result["reason"] = "TIED_PRIMARY"
        return result
    clip = int(p[1])-int(p[3]) if side == "L" else int(p[2])
    lo, hi = int(p[7]), int(p[8])
    left = (side == "L") == (p[4] == "+")
    pos = hi+INSET+clip if left else lo-INSET-clip
    result.update(mapq=int(p[11]), paired=pairs, clip=clip, contig=p[5], strand=p[4],
                  start=lo, end=hi, pos=pos)
    if p[5] != r["contig"]:
        result.update(status="CONFLICT", reason="CONTIG")
    elif p[4] != r["strand"]:
        result.update(status="CONFLICT", reason="STRAND")
    else:
        # On a reverse projection L must be beyond the upper target boundary
        # and R below the lower one. Both tests imply correctly ordered blocks.
        outside = hi <= int(r["start"]) if left else lo >= int(r["end"])
        error = abs(pos-int(r["start" if left else "end"]))
        result.update(expected_side=int(outside), error=error)
        if not outside:
            result.update(status="CONFLICT", reason="NOT_FLANKING")
        elif error > 2000:
            result.update(status="CONFLICT", reason="DISTANCE")
        else:
            result.update(status="MATCH", reason="WITHIN_2000")
    return result


def choose(candidates, row):
    """Select by score before inspecting the expected position."""
    if not candidates:
        return ['.']*5, '.', 'MISSING'
    score, chrom, strand, cut, gaps = max(candidates)
    detail = [chrom, strand, cut, score, gaps]
    offset = '.'
    if any(s >= score-10 and ((c, sense) != (chrom, strand) or abs(p-cut) > 100)
           for s, c, sense, p, _ in candidates):
        status = 'AMBIGUOUS'
    elif (chrom, strand) != (row['contig'], row['strand']):
        status = 'CONFLICT'
    else:
        offset = cut-(int(row['start'])+int(row['end']))//2
        status = 'MATCH' if abs(offset) <= 100 else 'CONFLICT'
    return detail, offset, status

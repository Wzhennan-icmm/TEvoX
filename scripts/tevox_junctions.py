"""Direct gapped realignment of both flanks around a predicted TE junction."""
from collections import Counter
from typing import NamedTuple
import re

INVALID = re.compile(b'[^ACGT]')
FLANK = 104
RADIUS = 360


class Match(NamedTuple):
    cut: int
    left: int
    right: int
    left_edits: int
    right_edits: int
    reason: str


def diverse(seq):
    """Reject low-complexity tracts by composition and 3-mer collisions."""
    if len(seq) < 24 or INVALID.search(seq):
        return False
    total = len(seq)-2
    counts = Counter(seq[i:i+3] for i in range(total))
    return (len(counts) >= min(19, total//2) and
            sum(v*(v-1) for v in counts.values()) <= .085*total*(total-1))


def costs(query, target):
    """Minimum edit distance to a substring ending at each target cut.

    The query is consumed end to end. In the bit-vector recurrence the
    free first row supplies a zero carry into the shifted positive mask.
    """
    if not query:
        raise ValueError('empty query')
    eq = {}
    for i, base in enumerate(query):
        eq[base] = eq.get(base, 0) | (1 << i)
    score = len(query)
    high = 1 << (score-1)
    pos, neg = ~0, 0
    result = [score]
    for base in target:
        match = eq.get(base, 0)
        union = match | neg
        diff = (((match & pos) + pos) ^ pos) | match
        plus, minus = neg | ~(diff | pos), pos & diff
        score += bool(plus & high) - bool(minus & high)
        plus <<= 1
        pos, neg = (minus << 1) | ~(union | plus), plus & union
        result.append(score)
    return result


def flank(query, target, predicted):
    """Return the best inner cut with an independently supported proximal end."""
    lo = max(0, predicted-RADIUS-len(query)-35)
    hi = min(len(target), predicted+RADIUS)
    if not 0 <= predicted <= len(target) or hi-lo < len(query):
        return None, 'EDGE'
    text = target[lo:hi]
    scores = costs(query, text)
    first = max(0, predicted-lo-RADIUS)
    best = min(scores[first:])
    if best > .37*len(query):
        return None, 'DIVERGENT'
    # Reject plausible competing ends independently of the other flank.
    candidates = [i for i in range(first, len(scores)) if scores[i] <= best+2]
    if candidates[-1]-candidates[0] > 22:
        return None, 'COMPETING'
    p = scores.index(best, first)
    if p < .70*len(query) or INVALID.search(text[max(0, p-len(query)):p]):
        return None, 'GAP_OR_EDGE'
    if costs(query[-32:], text[max(0,p-52):p])[-1] > 13:
        return None, 'WEAK_END'
    return (p+lo, best), ''


def repeated(target, cut):
    """A second near-identical junction inside the search window is unsafe."""
    q = target[cut-35:cut+35]
    region = target[max(0, cut-535):min(len(target), cut+535)]
    origin = min(cut, 535)
    return any(d <= 7 and abs(i-35-origin) > 40 for i, d in enumerate(costs(q, region)))


def tsd(left, right, overlap):
    """Allow small differences between estimated and observed duplication length."""
    return any(sum(x == y for x, y in zip(left[-n:], right[:n])) >= .75*n
               for n in range(max(4,overlap-3), overlap+4))


def locate(source, start, end, target, predicted):
    """Return the inferred cut and diagnostic in oriented, 0-based coordinates."""
    def reject(reason):
        return Match(-1, -1, -1, -1, -1, reason)

    if not FLANK <= start < end <= len(source)-FLANK or end-start < 40:
        return reject('SOURCE_EDGE_OR_LENGTH')
    if INVALID.search(source, start-FLANK, end+FLANK):
        return reject('SOURCE_GAP')
    left, right = source[start-FLANK:start], source[end:end+FLANK]
    if not diverse(left) or not diverse(right):
        return reject('SIMPLE_FLANK')
    l, reason = flank(left, target, predicted)
    if l is None:
        return reject('LEFT_'+reason)
    r, reason = flank(right[::-1], target[::-1], len(target)-predicted)
    if r is None:
        return reject('RIGHT_'+reason)
    a, u = l
    b, v = len(target)-r[0], r[1]
    span = b-a
    cut = (a+b)//2
    if a < 80 or b+80 > len(target) or INVALID.search(target, min(a,b)-60, max(a,b)+60):
        status = 'TARGET_GAP_OR_EDGE'
    elif span > min(5, .08*(end-start)) or span < -16:
        status = 'RESIDUE_OR_REARRANGEMENT'
    elif span < -5 and not tsd(left, right, -span):
        status = 'UNSUPPORTED_OVERLAP'
    elif abs(cut-predicted) > 125:
        status = 'DISTANT'
    elif repeated(target, cut):
        status = 'DUPLICATE'
    else:
        status = 'JOIN'
    return Match(cut if status == 'JOIN' else -1, a, b, u, v, status)

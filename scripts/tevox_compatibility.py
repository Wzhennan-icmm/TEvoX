"""Exact maximum compatibility for sparse, binary TE-insertion characters.

A locus can support several edges if there are unobserved genomes. It
scores only once on a tree, and cannot by itself resolve which edge to use.
"""
from functools import lru_cache


@lru_cache(maxsize=None)
def _subtrees(side):
    """Enumerate binary resolutions of one side, including its basal split.

    Bit i of a tree represents a clade whose taxon mask is i. Fix the last
    taxon outside the recursion to enumerate unrooted trees exactly once.
    """
    if not side & (side - 1):
        return (0,)
    results = []
    left = (side - 1) & side
    while left > (side ^ left):
        right = side ^ left
        for first in _subtrees(left):
            for second in _subtrees(right):
                results.append(first | second | (1 << side))
        left = (left - 1) & side
    return tuple(results)


@lru_cache(maxsize=4)
def _trees(n):
    rest = (1 << (n - 1)) - 1
    return tuple(tree ^ (1 << rest) for tree in _subtrees(rest))


@lru_cache(maxsize=4096)
def _possible(pattern):
    """Set of possible internal edges separating all observed ones and zeros."""
    if min(pattern.count('1'), pattern.count('0')) < 2:
        return 0
    yes = sum(1 << i for i, c in enumerate(pattern) if c == '1')
    no = sum(1 << i for i, c in enumerate(pattern) if c == '0')
    mask = 0
    for side in range(1, (1 << (len(pattern)-1))-1):
        if (side & yes == yes and not side & no) or (side & no == no and not side & yes):
            mask |= 1 << side
    return mask


def infer(taxa, patterns):
    """Return common splits and their minimum unique support over all optima."""
    n = len(taxa)
    if not 4 <= n <= 7:
        raise ValueError('compatibility inference requires 4 to 7 taxa')
    if any(not isinstance(g, str) or not g for g in taxa) or len(set(taxa)) != n:
        raise ValueError('expected distinct nonempty taxon names')
    weights = {}
    for pattern, count in patterns.items():
        if (not isinstance(pattern, str) or len(pattern) != n or set(pattern) - set('01?')
                or type(count) is not int or count < 0):
            raise ValueError('invalid binary character or locus count')
        possible = _possible(pattern)
        if possible and count:
            weights[possible] = weights.get(possible, 0) + count
    trees = _trees(n)
    scores = [sum(count for mask, count in weights.items() if mask & t) for t in trees]
    best = max(scores)
    optima = [t for t, score in zip(trees, scores) if score == best]
    common = optima[0]
    for tree in optima[1:]:
        common &= tree
    universe = frozenset(taxa)
    branches = {}
    while common:
        bit = common & -common
        common ^= bit
        side = bit.bit_length()-1
        clade = frozenset(g for i, g in enumerate(taxa) if side & (1 << i))
        key = min((clade, universe-clade), key=lambda s: (len(s), sorted(s)))
        # A character compatible with several edges of this topology is
        # informative globally but cannot be assigned uniquely to this edge.
        unique = min(sum(c for mask, c in weights.items() if mask & t == bit) for t in optima)
        branches[key] = dict(unique_loci=unique, eligible=unique >= 3)
    return branches, dict(total_trees=len(trees), optimal_trees=len(optima),
                          informative_loci=sum(weights.values()), compatible_loci=best,
                          min_unique_loci=3)


@lru_cache(maxsize=4)
def _rooted(n):
    """Represent each rooted tree by its proper, nonsingleton descendant sets."""
    full = (1 << n)-1
    trees = tuple(t ^ (1 << full) for t in _subtrees(full))
    # For each possible descendant set, a bit per tree displaying it.
    owners = [0] * (full+1)
    for i, tree in enumerate(trees):
        while tree:
            bit = tree & -tree
            owners[bit.bit_length()-1] |= 1 << i
            tree ^= bit
    return trees, owners


@lru_cache(maxsize=4096)
def _insertion_pattern(pattern):
    """One gain on a branch can explain any subset of its sampled descendants."""
    if pattern.count('1') < 2 or '0' not in pattern:
        return 0, 0
    yes = sum(1 << i for i, c in enumerate(pattern) if c == '1')
    unknown = sum(1 << i for i, c in enumerate(pattern) if c == '?')
    owners = _rooted(len(pattern))[1]
    mask = compatible = 0
    subset = unknown
    while True:
        mask |= 1 << (yes | subset)
        compatible |= owners[yes | subset]
        if not subset:
            break
        subset = (subset-1) & unknown
    return mask, compatible


def _maxima(count, votes):
    """Bit-sliced addition of nonnegative weights across all trees in parallel."""
    planes = []
    for mask, weight in votes:
        while weight:
            power = weight & -weight
            i = power.bit_length()-1
            carry = mask
            while carry:
                if i >= len(planes):
                    planes.extend([0]*(i+1-len(planes)))
                planes[i], carry = planes[i] ^ carry, planes[i] & carry
                i += 1
            weight ^= power
    winners, score = (1 << count)-1, 0
    for plane in reversed(planes):
        high = winners & plane
        score *= 2
        if high:
            score += 1
            winners = high
    return winners, score


def infer_insertion(taxa, patterns):
    """Polarized compatibility. Optimize the root, report unrooted consensus."""
    n = len(taxa)
    if not 4 <= n <= 7:
        raise ValueError('insertion inference requires 4 to 7 taxa')
    if any(not isinstance(g, str) or not g for g in taxa) or len(set(taxa)) != n:
        raise ValueError('expected distinct nonempty taxon names')
    weights, votes = {}, []
    for pattern, count in patterns.items():
        if (not isinstance(pattern, str) or len(pattern) != n or set(pattern) - set('01?')
                or type(count) is not int or count < 0):
            raise ValueError('invalid insertion character or locus count')
        possible, matches = _insertion_pattern(pattern)
        if possible and count:
            weights[possible] = weights.get(possible, 0) + count
            votes.append((matches, count))
    trees, owners = _rooted(n)
    winners, score = _maxima(len(trees), votes)
    full = (1 << n)-1
    universe = frozenset(taxa)
    branches = {}
    for side in range(1, (1 << (n-1))-1):
        if not side & (side-1):
            continue
        opposite = full ^ side
        if winners & ~(owners[side] | owners[opposite]):
            continue
        # Ignore root position, even if the optimal trees disagree on it.
        edge = (1 << side) | (1 << opposite)
        minimum = score
        candidates = winners
        while candidates:
            bit = candidates & -candidates
            tree = trees[bit.bit_length()-1]
            unique = sum(c for mask, c in weights.items()
                         if (mask & tree & edge) and not (mask & tree & ~edge))
            minimum = min(minimum, unique)
            if not minimum:
                break
            candidates ^= bit
        clade = frozenset(g for i, g in enumerate(taxa) if side & (1 << i))
        key = min((clade, universe-clade), key=lambda s: (len(s), sorted(s)))
        branches[key] = dict(unique_loci=minimum, eligible=minimum >= 3)
    return branches, dict(total_trees=len(trees), optimal_trees=bin(winners).count('1'),
                          compatible_loci=score, informative_loci=sum(weights.values()),
                          min_unique_loci=3)

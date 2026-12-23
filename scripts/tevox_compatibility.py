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

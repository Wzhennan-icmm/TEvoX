"""Deterministic neighbor joining and topology-only Newick for TEvoX."""

from itertools import combinations
from math import fsum, isfinite
from typing import Dict, FrozenSet, Iterable, Mapping, Optional, Sequence, Tuple


Split = FrozenSet[str]
MIN_LENGTH = 1e-12


def _labels(taxa: Sequence[str]) -> Tuple[str, ...]:
    names = tuple(taxa)
    if len(names) < 3:
        raise ValueError("neighbor joining requires at least three taxa")
    for name in names:
        if (not isinstance(name, str) or not name or not name.isprintable()
                or any(c.isspace() or c in "(),:;[]'\"" for c in name)):
            raise ValueError(f"invalid unquoted Newick taxon {name!r}")
    if len(set(names)) != len(names):
        raise ValueError("duplicate taxon")
    return tuple(sorted(names))


def _canonical(side: Split, universe: Split, first: str) -> Split:
    # For equal sizes the side containing the smallest label sorts first.
    if len(side) * 2 > len(universe) or (
            len(side) * 2 == len(universe) and first not in side):
        return universe - side
    return side


def infer(taxa: Sequence[str],
          distances: Dict[Tuple[str, str], float]) -> Dict[Split, float]:
    """Return positive nontrivial unrooted splits and their NJ edge lengths.

    Supply exactly one finite nonnegative distance per unordered pair, keyed
    by the two labels in lexical order. Inputs are never modified. Negative
    limbs and rounding-scale edges are contracted only at extraction, never
    by clamping the distances used in a later reduction.
    """
    names = _labels(taxa)
    n = len(names)
    universe = frozenset(names)
    matrix = [[0.0] * n for _ in names]
    for i, j in combinations(range(n), 2):
        key = names[i], names[j]
        if key not in distances:
            raise ValueError(f"missing distance for pair {key!r}")
        value = distances[key]
        if (isinstance(value, bool) or not isinstance(value, (float, int))
                or not isfinite(value) or value < 0):
            raise ValueError(f"invalid distance for pair {key!r}")
        matrix[i][j] = matrix[j][i] = float(value)
    if len(distances) != n * (n - 1) // 2:
        raise ValueError("unexpected distance key, expected sorted distinct taxon pairs")
    # A common scale does not affect the NJ criterion. Only rescale when
    # very large finite distances could overflow row sums or reductions.
    largest = max(distances.values())
    scale = largest if largest > 1e150 else 1.0
    if scale != 1.0:
        for row in matrix:
            for i in range(n):
                row[i] /= scale

    # Each active row is indexed by its lexically smallest original leaf.
    # Reusing the smaller row preserves that ordering through every join,
    # giving a reproducible tie-break for equal Q values.
    active = {i: frozenset([name]) for i, name in enumerate(names)}
    result = {}

    def record(i: int, length: float) -> None:
        length *= scale
        if length > MIN_LENGTH and 1 < len(active[i]) < n - 1:
            result[_canonical(active[i], universe, names[0])] = length

    while len(active) > 3:
        m = len(active) - 2
        totals = {i: fsum(matrix[i][j] for j in active) for i in active}
        _, i, j = min((m * matrix[i][j] - totals[i] - totals[j], i, j)
                      for i, j in combinations(active, 2))
        distance = matrix[i][j]
        left = (distance + (totals[i] - totals[j]) / m) / 2
        record(i, left)
        record(j, distance - left)
        active[i] = active[i] | active.pop(j)
        for k in active:
            if k != i:
                reduced = (matrix[i][k] + matrix[j][k] - distance) / 2
                matrix[i][k] = matrix[k][i] = reduced

    # Three incident edges close the unrooted tree. No artificial root edge
    # is counted and each surviving bipartition is recorded exactly once.
    a, b, c = active
    for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
        record(i, (matrix[i][j] + matrix[i][k] - matrix[j][k]) / 2)
    return result


def hierarchy(taxa: Sequence[str], splits: Iterable[Split],
              outgroup: Optional[str] = None
              ) -> Tuple[Split, Dict[Split, Tuple[Split, ...]]]:
    """Return the root clade and ordered children for each internal clade.

    Internal keys are inserted bottom up. With no outgroup the display
    vertex is the neighbour of the smallest taxon. An outgroup inserts a
    root on that tip's edge. Singleton leaves have no dictionary entries.
    """
    names = _labels(taxa)
    universe = frozenset(names)
    if outgroup is not None and outgroup not in universe:
        raise ValueError(f"unknown outgroup {outgroup!r}")
    anchor = names[0] if outgroup is None else outgroup
    clades = set()
    for raw in splits:
        side = frozenset(raw)
        if not side <= universe or not 1 < len(side) < len(names) - 1:
            raise ValueError(f"invalid internal split {sorted(side)!r}")
        clades.add(universe - side if anchor in side else side)

    # Orient all splits away from the anchor. Compatible clades must be
    # nested or disjoint, so we can assemble them bottom up without recursion.
    forest = {frozenset([name]) for name in names}
    children = {}
    if outgroup is not None:
        clades.add(universe - {outgroup})
    clades.add(universe)
    for clade in sorted(clades, key=lambda s: (len(s), min(s))):
        parts = [part for part in forest if not part.isdisjoint(clade)]
        if any(not part <= clade for part in parts):
            raise ValueError("incompatible splits cannot form a tree")
        if outgroup is not None and clade == universe:
            parts.sort(key=lambda part: outgroup not in part)
        else:
            parts.sort(key=min)
        children[clade] = tuple(parts)
        forest.difference_update(parts)
        forest.add(clade)
    return universe, children


def newick(taxa: Sequence[str], splits: Iterable[Split],
           support: Optional[Mapping[Split, float]] = None,
           outgroup: Optional[str] = None) -> str:
    """Render retained splits, optionally with support percentages.

    Callers select supported splits before rendering. Omitted splits give
    multifurcations. No branch lengths, times or extra support labels are
    inferred here.
    """
    root, children = hierarchy(taxa, splits, outgroup)
    first = min(root)
    tree = {frozenset([name]): name for name in root}
    for clade, parts in children.items():
        text = "(" + ",".join(tree.pop(part) for part in parts) + ")"
        if support is not None and len(clade) < len(root) - 1:
            key = _canonical(clade, root, first)
            if key in support:
                value = support[key]
                if (isinstance(value, bool) or not isinstance(value, (float, int))
                        or not isfinite(value) or not 0 <= value <= 100):
                    raise ValueError(f"invalid support for split {sorted(key)!r}")
                text += f"{value:.2f}".rstrip("0").rstrip(".")
        tree[clade] = text
    return tree[root] + ";"

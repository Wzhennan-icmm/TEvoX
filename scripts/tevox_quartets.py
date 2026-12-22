"""Exact maximum quartet agreement and conservative unrooted consensus.

Each decisive four-taxon comparison has unit weight, independently of how
many loci could be scored for that particular subset of taxa. Neither
missing taxa nor uninformative site patterns cast votes.
"""

from functools import lru_cache
from itertools import combinations
from math import prod


MIN_TAXA = 4
MAX_TAXA = 12
_NAMES = ("AB|CD", "AC|BD", "AD|BC")
_count = getattr(int, "bit_count", lambda x: bin(x).count("1"))


@lru_cache(maxsize=None)
def _layout(n):
    """Index the three alternative bipartitions of each ordered quartet."""
    quartets = []
    indices = {}
    for tips in combinations(range(n), 4):
        mask = sum(1 << i for i in tips)
        for offset, partner in enumerate(tips[1:]):
            pair = (1 << tips[0]) | (1 << partner)
            index = 3 * len(quartets) + offset
            indices[pair, mask ^ pair] = indices[mask ^ pair, pair] = index
        quartets.append((tips, mask))
    return quartets, indices


@lru_cache(maxsize=8192)
def _ballots(pattern):
    """Only fully observed 2:2 subsets can distinguish the alternatives."""
    _, indices = _layout(len(pattern))
    positive = [1 << i for i, x in enumerate(pattern) if x == "1"]
    empty = [1 << i for i, x in enumerate(pattern) if x == "0"]
    return tuple(indices[a | b, c | d] for a, b in combinations(positive, 2)
                 for c, d in combinations(empty, 2))


def _vote(names, counts, min_votes):
    quartets, _ = _layout(len(names))
    rows = []
    pairs = set()
    decisive = missing = tied = low = winners = 0
    for i, (tips, _) in enumerate(quartets):
        votes = counts[3 * i:3 * i + 3]
        best = max(votes)
        winner = None
        if not best:
            status = "MISSING"
            missing += 1
        elif votes.count(best) > 1:
            status = "TIED"
            tied += 1
        elif best < min_votes:
            status = "LOW_VOTES"
            low += 1
        else:
            status = "DECISIVE"
            decisive += 1
            pairs.update(combinations(tips, 2))
            offset = votes.index(best)
            winner = _NAMES[offset]
            winners |= 1 << (3 * i + offset)
        rows.append(dict(taxa=[names[j] for j in tips], ab_cd=votes[0],
                         ac_bd=votes[1], ad_bc=votes[2], winner=winner, status=status))
    return winners, dict(quartets_total=len(rows), quartets_informative=len(rows) - missing,
                         quartets_decisive=decisive, quartets_missing=missing,
                         quartets_tied=tied, quartets_low_votes=low,
                         pairs_covered=len(pairs), pairs_total=len(names) * (len(names) - 1) // 2,
                         quartet_votes=rows)


@lru_cache(maxsize=2)
def _schedule(n):
    """Precompute the tripartitions of the taxa for repeated bootstrap fits.

    For a subset S, paired[S] contains quartet topologies with a pair on
    each side of S. lone[S] contains all topologies with one tip in S.
    The third subtree at each binary join is everything outside the join.
    """
    quartets, indices = _layout(n)
    full = (1 << n) - 1
    paired, lone = [0] * (full + 1), [0] * (full + 1)
    for side in range(1, full):
        for i, (_, quartet) in enumerate(quartets):
            hit = side & quartet
            size = _count(hit)
            if size == 2:
                paired[side] |= 1 << indices[hit, quartet ^ hit]
            elif size == 1:
                lone[side] |= 7 << (3 * i)

    # The final tip anchors the traversal. It never enters a joined subset.
    # Ordering the children removes the symmetric copy of every join.
    schedule = []
    for side in range(1, 1 << (n - 1)):
        other = full ^ side
        joins = []
        left = (side - 1) & side
        while left > (side ^ left):
            right = side ^ left
            compatible = ((paired[left] & lone[right]) |
                          (paired[right] & lone[other]) |
                          (paired[other] & lone[left]))
            joins.append((left, right, compatible))
            left = (left - 1) & side
        if joins:
            schedule.append((side, joins))
    return schedule


def _consensus(n, winners):
    """Optimize all binary trees and intersect the splits of all optima.

    A quartet is counted exactly at the two branching vertices of its
    induced subtree. There the three incident groups contain 2, 1, 1 tips,
    with the doubleton identifying one of the two displayed pairs. Thus
    the additive vertex score is twice the number of agreeing quartets.
    """
    if not winners:
        return [], 0, prod(range(3, 2 * n - 4, 2))
    size = 1 << (n - 1)
    scores, common, ways = [0] * size, [0] * size, [1] * size
    for side, joins in _schedule(n):
        best = -1
        for left, right, compatible in joins:
            score = scores[left] + scores[right] + _count(compatible & winners)
            if score > best:
                best = score
                ways[side] = ways[left] * ways[right]
                common[side] = common[left] | common[right]
            elif score == best:
                ways[side] += ways[left] * ways[right]
                common[side] &= common[left] | common[right]
        scores[side] = best
        # Bit k records whether all best arrangements contain clade k.
        common[side] |= 1 << side
    splits = [k for k in range(1, size - 1) if common[-1] & (1 << k)]
    return splits, scores[-1] // 2, ways[-1]


def _groups(full, edge, splits):
    """Maximal proper clades within each side, plus any ungrouped tips."""
    for side in (edge, full ^ edge):
        nested = [child for split in splits for child in (split, full ^ split)
                  if child != side and child & side == child]
        remaining = side
        # Compatible splits are nested or disjoint once oriented into side.
        for child in sorted(nested, key=_count, reverse=True):
            if child & remaining == child:
                yield child
                remaining ^= child
        while remaining:
            leaf = remaining & -remaining
            yield leaf
            remaining ^= leaf


def _local_support(names, splits, winners, coverage="tips"):
    """Count only quartets that distinguish exactly one consensus edge.

    These sample distinct incident subtrees on each side of the edge.
    The same rule handles multifurcations without refining them arbitrarily.
    """
    quartets, indices = _layout(len(names))
    counts = {s: [0, 0, 0, 0] for s in splits}
    for i, (_, quartet) in enumerate(quartets):
        crossed = [s for s in splits if _count(s & quartet) == 2]
        if len(crossed) != 1:
            continue
        side, = crossed
        row = counts[side]
        row[0] += 1
        pair = side & quartet
        if winners & (1 << indices[pair, quartet ^ pair]):
            row[1] += 1
            row[3] |= quartet
        elif winners & (7 << (3 * i)):
            row[2] += 1
    branches = {}
    universe = frozenset(names)
    for side, (total, votes, conflicts, tips) in counts.items():
        clade = frozenset(g for i, g in enumerate(names) if side & (1 << i))
        key = min((clade, universe - clade), key=lambda s: (len(s), sorted(s)))
        covered = _count(tips)
        if coverage == "groups":
            groups = tuple(_groups((1 << len(names)) - 1, side, splits))
            represented = sum(bool(tips & group) for group in groups)
        reason = ("NO_LOCAL_SUPPORT" if not votes else
                  "TIED_OR_CONFLICTING" if votes <= conflicts else
                  "INCOMPLETE_TIP_SUPPORT" if coverage == "tips" and covered < len(names) else
                  "INCOMPLETE_GROUP_SUPPORT" if coverage == "groups" and represented < len(groups)
                  else "ELIGIBLE")
        branches[key] = dict(total=total, votes=votes, conflicts=conflicts,
                             covered_tips=covered, eligible=reason == "ELIGIBLE",
                             reason=reason)
        if coverage == "groups":
            branches[key].update(covered_groups=represented, total_groups=len(groups))
    return branches


def infer(taxa, patterns, min_votes=3, coverage="tips"):
    """Return strict-consensus branch diagnostics and JSON-ready vote counts.

    Each pattern is a string of 1/0/? in the supplied taxon order, mapped
    to its locus multiplicity. The best of three alternatives must be unique
    and have at least min_votes observations. Branch keys use the smaller
    side of a split, breaking equal-size ties lexically. With coverage
    set to "groups", every subtree immediately adjacent to the edge in
    the strict consensus needs a representative in a supporting quartet.
    """
    if coverage not in ("tips", "groups"):
        raise ValueError("quartet coverage must be tips or groups")
    taxa = tuple(taxa)
    n = len(taxa)
    if not MIN_TAXA <= n <= MAX_TAXA:
        raise ValueError(f"quartet inference requires {MIN_TAXA} to {MAX_TAXA} taxa")
    if any(not isinstance(s, str) or not s for s in taxa) or len(set(taxa)) != n:
        raise ValueError("expected unique nonempty taxon names")
    if type(min_votes) is not int or min_votes < 1:
        raise ValueError("min_votes must be a positive integer")
    names = tuple(sorted(taxa))
    order = [taxa.index(g) for g in names] if names != taxa else None
    counts = [0] * (3 * len(_layout(n)[0]))
    for pattern, count in patterns.items():
        if not isinstance(pattern, str) or len(pattern) != n or set(pattern) - set("01?"):
            raise ValueError("invalid quartet pattern")
        if type(count) is not int or count < 0:
            raise ValueError("invalid pattern multiplicity")
        if order:
            pattern = "".join(pattern[i] for i in order)
        for index in _ballots(pattern):
            counts[index] += count
    winners, diagnostics = _vote(names, counts, min_votes)
    splits, score, ways = _consensus(n, winners)
    diagnostics.update(quartets_agreeing=score, optimal_trees=ways)
    return _local_support(names, splits, winners, coverage), diagnostics

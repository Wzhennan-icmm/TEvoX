#!/usr/bin/env python3
"""Score an unrooted Newick topology against a reference, independently of TEvoX."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path


class Newick:
    """Read one tree, keeping only leaf names and descendant sets."""

    def __init__(self, text):
        self.text = text
        self.i = 0
        self.tips = set()
        self.groups = []

    def peek(self):
        while self.i < len(self.text):
            ch = self.text[self.i]
            if ch == '[':
                depth = 1
                self.i += 1
                while depth and self.i < len(self.text):
                    ch = self.text[self.i]
                    depth += (ch == '[') - (ch == ']')
                    self.i += 1
                if depth:
                    raise ValueError('unclosed Newick comment')
            elif ch.isspace():
                self.i += 1
            else:
                return ch
        return None

    def label(self):
        first = self.peek()
        if first is None or first in '(),:;]':
            return ''
        if first == "'":
            self.i += 1
            parts = []
            while self.i < len(self.text):
                char = self.text[self.i]
                self.i += 1
                if char == "'":
                    if self.text[self.i:self.i+1] != "'":
                        return ''.join(parts)
                    self.i += 1
                parts.append(char)
            raise ValueError('unclosed quoted label')
        start = self.i
        while self.i < len(self.text):
            ch = self.text[self.i]
            if ch.isspace() or ch in "(),:;[]'":
                break
            self.i += 1
        return self.text[start:self.i]

    def subtree(self):
        if self.peek() == '(':
            self.i += 1
            group = self.subtree().copy()
            if self.peek() != ',':
                raise ValueError('internal nodes need at least two children')
            while self.peek() == ',':
                self.i += 1
                group.update(self.subtree())
            if self.peek() != ')':
                raise ValueError('expected closing parenthesis')
            self.i += 1
            self.label()  # Internal names and numeric support do not change topology.
            self.groups.append(group)
        else:
            name = self.label()
            if not name.strip() or name in self.tips:
                raise ValueError(f'missing or duplicate taxon: {name!r}')
            self.tips.add(name)
            group = {name}
        if self.peek() == ':':
            self.i += 1
            if not math.isfinite(float(self.label())):
                raise ValueError('non-finite branch length')
        return group

    def parse(self):
        self.subtree()
        if self.peek() != ';':
            raise ValueError('expected Newick terminator ;')
        self.i += 1
        if self.peek() is not None:
            raise ValueError('expected exactly one Newick tree')
        return self


def other(side, taxa):
    return taxa.difference(side)


def split(side, taxa):
    """A split and its complement share the same canonical tuple."""
    complement = other(side, taxa)
    if len(side) < 2 or len(complement) < 2:
        return None
    return min((tuple(sorted(side)), tuple(sorted(complement))),
               key=lambda s: (len(s), s))


def restricted(groups, taxa):
    # Restricting both sides of every edge and deduplicating implements
    # pruning and suppression of degree-two vertices without rerooting.
    return {split(taxa.intersection(group), taxa) for group in groups} - {None}


def compatible(a, b, taxa):
    left, right = set(a), set(b)
    return not (left & right and left - right and right - left and taxa - left - right)


def quartets(reference, prediction, taxa):
    if len(taxa) > 24:
        return None
    counts = dict(total=0, matched=0, conflicting=0, unresolved=0,
                  reference_only_unresolved=0, both_unresolved=0)
    for group in itertools.combinations(sorted(taxa), 4):
        subset = set(group)
        truth = restricted(reference, subset)
        result = restricted(prediction, subset)
        if len(truth) > 1 or len(result) > 1:
            raise ValueError('inconsistent quartet resolution')
        counts['total'] += 1
        if truth and result:
            key = 'matched' if truth == result else 'conflicting'
        elif truth:
            key = 'unresolved'
        elif result:
            key = 'reference_only_unresolved'
        else:
            key = 'both_unresolved'
        counts[key] += 1
    return counts


def score(reference, tree=None, taxa=None):
    if (tree is None) == (taxa is None):
        raise ValueError('supply a tree or a taxon list')
    ref = Newick(reference).parse()
    if tree is None:
        names = [label.strip() for label in taxa.split(',')]
        if '' in names or len(set(names)) != len(names):
            raise ValueError('empty or duplicate taxon in --taxa')
        tips, observed = set(names), set()
    else:
        pred = Newick(tree).parse()
        tips = pred.tips
        observed = restricted(pred.groups, tips)
    if tips - ref.tips:
        raise ValueError(f'unknown taxa: {sorted(tips - ref.tips)}')
    if len(tips) < 4:
        raise ValueError('at least four taxa required for an unrooted internal split')
    expected = restricted(ref.groups, tips)
    hits = expected & observed
    extra, missed = observed - expected, expected - observed
    conflicts = {x for x in extra if any(not compatible(x, y, tips) for y in expected)}
    capacity = len(tips) - 3
    rf = len(extra) + len(missed)
    return dict(taxa=sorted(tips), excluded_reference_taxa=sorted(ref.tips - tips),
                input_type='newick' if tree is not None else 'unresolved_taxon_set',
                reference_newick=reference, predicted_newick=tree,
                max_splits=capacity, reference_splits=len(expected), predicted_splits=len(observed),
                true_positive=len(hits), false_positive=len(extra), false_negative=len(missed),
                precision=len(hits) / len(observed) if observed else None,
                recall=len(hits) / len(expected) if expected else None,
                resolution=len(observed) / capacity, rf_distance=rf, rf_normalized=rf/(2*capacity),
                matched_sides=sorted(hits), missed_sides=sorted(missed),
                conflicting_sides=sorted(conflicts), compatible_extra_sides=sorted(extra - conflicts),
                quartets=quartets(expected, observed, tips))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', required=True, help='one literal Newick reference tree')
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--tree', type=Path, help='file with one inferred Newick tree')
    group.add_argument('--taxa', help='comma-separated taxa if no branches were resolved')
    parser.add_argument('--output', type=Path, required=True, help='new JSON file')
    args = parser.parse_args()
    try:
        raw = args.tree.read_bytes() if args.tree is not None else None
        result = score(args.reference, raw.decode('utf-8-sig') if raw is not None else None, args.taxa)
        result['tree_sha256'] = hashlib.sha256(raw).hexdigest() if raw is not None else None
        result['scorer_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        with args.output.open('x', encoding='utf-8') as out:
            json.dump(result, out, ensure_ascii=False, indent=2, allow_nan=False, sort_keys=True)
            out.write('\n')
    except (OSError, ValueError, RecursionError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()

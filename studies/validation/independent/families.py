#!/usr/bin/env python3
"""Refit insertion trees without DNAREP1_DM and audit whole-family dependence."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
from pathlib import Path
import random
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "orthology"))
from linkage import GAP, REPLICATES, SEED, components
from tevox_compatibility import infer_insertion, _insertion_pattern, _maxima, _rooted
from tevox_tree import EMPTY, PRESENT, PROJECTED, sha256

THRESHOLD = 70.0
MIN_FAMILIES = 3
NO_NAME = {"", ".", "-", "?", "NA", "N/A", "NONE", "UNKNOWN", "UNCLASSIFIED",
           "AMBIGUOUS", "MIXED", "OTHER", "NULL", "UNSPECIFIED", "UNRESOLVED"}
# Optional study columns are excluded when finding samples in a narrow evidence table.
METADATA = {"locus_id", "unique_split_in_single_optimum", "new_calls", "families",
            "original_members", "merged_groups", "positions"}


def family_name(field):
    """Discard ambiguity. Collapse case and known LTR/internal suffixes."""
    tokens = [x.strip().upper() for x in field.split(",")]
    if any(re.search(r"(?<![A-Z0-9])DNA[._ -]*REP[._ -]*1(?![0-9])", x) for x in tokens):
        return None, "DNAREP1_DM"
    names = set()
    for token in tokens:
        if (token in NO_NAME or not re.fullmatch(r"[A-Z0-9][A-Z0-9_.-]*", token)):
            return None, "missing_or_ambiguous"
        name = re.sub(r"(?:_I(?:-INT)?|_LTR|-INT)$", "", token)
        if name in NO_NAME:
            return None, "missing_or_ambiguous"
        names.add(name)
    if len(names) != 1:
        return None, "multiple_families"
    return names.pop(), None


def exclusion_key(label):
    """Map optional exclusion labels without changing legacy family grouping."""
    token = label.strip().upper()
    if re.fullmatch(r"TART[._ -]*DV(?:[._ -]+(?:I|INT|INTERNAL|LTR))*", token):
        return "TART_DV"
    name, reason = family_name(token)
    if reason == "DNAREP1_DM":
        return reason
    return name


def excluded_labels(labels):
    result = set()
    for label in labels:
        key = exclusion_key(label)
        if not key or "," in label:
            raise ValueError(f"expected a single family name, got {label!r}")
        if key != "DNAREP1_DM":
            result.add(key)
    return result


def coordinates(lid, taxa, pattern, field):
    remaining = {g for g, state in zip(taxa, pattern) if state != "?"}
    for position in field.split(","):
        match = re.fullmatch(r"([^/]+)/(.+):(\d+)-(\d+)", position)
        if not match:
            raise ValueError(f"{lid}: malformed position {position!r}")
        taxon, contig, a, b = match.groups()
        if taxon not in remaining or contig == "." or int(a) > int(b):
            raise ValueError(f"{lid}: invalid or repeated placement {position!r}")
        remaining.remove(taxon)
        yield (taxon, contig), (int(a), int(b), lid)
    if remaining:
        raise ValueError(f"{lid}: missing coordinates for {sorted(remaining)}")


def read_evidence(path, direct=None, exclude=()):
    exclusions = excluded_labels(exclude)
    patterns, groups, seen = {}, {}, set()
    omitted, aliases, tracks = defaultdict(list), defaultdict(set), defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        fields = rows.fieldnames or []
        if len(set(fields)) != len(fields) or not {"locus_id", "families", "positions"} <= set(fields):
            raise ValueError("missing or duplicate columns in evidence table")
        taxa = [k for k in fields if k not in METADATA]
        if not 4 <= len(taxa) <= 7 or any(not x.strip() or "," in x for x in taxa):
            raise ValueError("expected 4-7 distinct sample columns")
        for row in rows:
            lid = row["locus_id"]
            if (None in row or None in row.values() or not lid or lid == "." or lid in seen
                    or any(row[t] not in ("0", "1", "?") for t in taxa)):
                raise ValueError(f"invalid or duplicate evidence row {rows.line_num}")
            seen.add(lid)
            group, reason = family_name(row["families"])
            if exclusions and reason != "DNAREP1_DM":
                # The whole locus is dropped if any direct member is excluded.
                found = exclusions.intersection(exclusion_key(x) for x in row["families"].split(","))
                if found:
                    reason = min(found)
            pattern = "".join(row[t] for t in taxa)
            if reason:
                omitted[reason].append(lid)
                continue
            if pattern.count("1") < 2 or "0" not in pattern:
                omitted["uninformative"].append(lid)
                continue
            for key, interval in coordinates(lid, taxa, pattern, row["positions"]):
                tracks[key].append(interval)
            if direct is not None:
                members = row.get("original_members", "")
                direct[lid] = {s.partition("/")[0] for s in members.split(",") if "/" in s}
            patterns[lid], groups[lid] = pattern, group
            aliases[group].update(x.strip() for x in row["families"].split(","))
    filters = dict(input_loci=len(seen), included_loci=len(patterns),
        excluded={k: sorted(v) for k, v in omitted.items()},
        labels={k: sorted(v) for k, v in aliases.items()})
    if exclusions:
        filters["excluded_families"] = sorted(exclusions | {"DNAREP1_DM"})
    return taxa, patterns, groups, tracks, filters


def splits(taxa):
    """Canonical labels for every nontrivial unrooted bipartition."""
    n = len(taxa)
    for size in range(2, n//2+1):
        for side in combinations(sorted(taxa), size):
            if 2*size < n or min(taxa) in side:
                yield ",".join(side)


def winning_trees(n, counts, stats):
    top, score = _maxima(stats["total_trees"], [(_insertion_pattern(p)[1], v)
                                               for p, v in counts.items()])
    if score != stats["compatible_loci"] or bin(top).count("1") != stats["optimal_trees"]:
        raise ValueError("optimal topology mismatch")
    trees = _rooted(n)[0]
    while top:
        idx = top & -top
        yield trees[idx.bit_length()-1]
        top ^= idx


def shared_positions(taxa, counts, branches, stats):
    """A unique character must hit the split on every optimum with no other placement."""
    n = len(taxa)
    full = (1 << n)-1
    union = 0
    shared = -1
    for tree in winning_trees(n, counts, stats):
        union |= tree
        shared &= tree
    masks = {p: _insertion_pattern(p)[0] for p in counts}
    for side, result in branches.items():
        edge = sum(1 << i for i, t in enumerate(taxa) if t in side)
        bit = (1 << edge) | (1 << (full ^ edge))
        # The observed presences are nonempty, so a single character cannot
        # be compatible with both complementary sides of an unrooted edge.
        unique = {p for p, mask in masks.items() if (mask & shared & bit)
                  and not (mask & union & ~bit)}
        yield ",".join(sorted(side)), unique


def fit(taxa, patterns, groups):
    """Distinguish minimum support from intersection of unique IDs on tied optima."""
    counts = Counter(patterns.values())
    branches, stats = infer_insertion(taxa, counts)
    full = (1 << len(taxa))-1
    masks = {p: _insertion_pattern(p)[0] for p in counts}
    winners = list(winning_trees(len(taxa), counts, stats))
    details = {}
    for side, result in branches.items():
        edge = sum(1 << i for i, t in enumerate(taxa) if t in side)
        bit = (1 << edge) | (1 << (full ^ edge))
        per_tree = []
        for tree in winners:
            unique = {p for p, mask in masks.items() if (mask & tree & bit)
                      and not (mask & tree & ~bit)}
            per_tree.append({lid for lid, p in patterns.items() if p in unique})
        if min(map(len, per_tree)) != result["unique_loci"]:
            raise ValueError("unique site count mismatch")
        shared = set.intersection(*per_tree)
        union = set.union(*per_tree)
        families = defaultdict(list)
        for lid in sorted(shared):
            families[groups[lid]].append(lid)
        details[",".join(sorted(side))] = dict(
            eligible=result["eligible"], min_unique_loci=result["unique_loci"],
            unique_in_all=sorted(shared), unique_in_some_only=sorted(union-shared),
            families_in_all=dict(families), families_in_some_only=sorted({groups[k] for k in union}-families.keys()))
    common = []
    for split, unique in shared_positions(taxa, counts, branches, stats):
        expected = sorted(lid for lid, p in patterns.items() if p in unique)
        if expected != details[split]["unique_in_all"]:
            raise ValueError("inconsistent unique support on tied trees")
        if len(expected) >= stats["min_unique_loci"]:
            common.append(split)
    return dict(**stats, branches=details, common_eligible=sorted(common),
                eligible=sorted(k for k, v in details.items() if v["eligible"]))


def bootstrap(taxa, patterns, blocks):
    """Same draws as linkage.py, with a second, shared-ID support counter."""
    rng = random.Random(SEED)
    units = [[patterns[lid] for lid in group] for group in blocks]
    hits, common = Counter(), Counter()
    sizes = []
    for _ in range(REPLICATES):
        sample = Counter(p for unit in rng.choices(units, k=len(units)) for p in unit)
        edges, stats = infer_insertion(taxa, sample)
        eligible = {k: v for k, v in edges.items() if v["eligible"]}
        names = [",".join(sorted(side)) for side in eligible]
        hits.update(names)
        if stats["optimal_trees"] == 1:
            common.update(names)
        elif eligible:
            for key, unique in shared_positions(taxa, sample, eligible, stats):
                if sum(sample[p] for p in unique) >= stats["min_unique_loci"]:
                    common[key] += 1
        sizes.append(stats["informative_loci"])
    return dict(units=len(units), min_loci=min(sizes), max_loci=max(sizes),
                eligible_replicates={k: hits[k] for k in splits(taxa)},
                support_pct={k: 100*hits[k]/REPLICATES for k in splits(taxa)},
                common_replicates={k: common[k] for k in splits(taxa)},
                common_support_pct={k: 100*common[k]/REPLICATES for k in splits(taxa)})


def stability(taxa, full, tests, draws):
    """Apply the predeclared gates to all splits, including competing ones."""
    result = {}
    for edge in splits(taxa):
        reasons = []
        if edge not in full["branches"]:
            reasons.append("not_in_consensus")
        elif edge not in full["common_eligible"]:
            reasons.append("few_shared_unique_loci")
        if len(full["branches"].get(edge, {}).get("families_in_all", {})) < MIN_FAMILIES:
            reasons.append("few_families")
        for kind in ("loci", "blocks", "families"):
            if draws[kind]["common_support_pct"][edge] < THRESHOLD:
                reasons.append("low_"+kind+"_support")
        failed = [name for name, test in tests.items() if edge not in test["common_eligible"]]
        if failed:
            reasons.append("absent_after_family_removal")
        result[edge] = dict(stable=not reasons, failed_gates=reasons, missing_after_deletion=failed)
    return result


def analyze(taxa, patterns, groups, tracks):
    families = defaultdict(list)
    for lid in sorted(patterns):
        families[groups[lid]].append(lid)
    blocks = components(patterns, tracks)
    full = fit(taxa, patterns, groups)
    tests = {}
    for name, dropped in sorted(families.items()):
        remaining = {lid: p for lid, p in patterns.items() if groups[lid] != name}
        model = fit(taxa, remaining, groups)
        tests[name] = dict(**model, removed_loci=len(dropped),
                           lost=sorted(set(full["eligible"])-set(model["eligible"])),
                           gained=sorted(set(model["eligible"])-set(full["eligible"])))
    draws = dict(replicates=REPLICATES, seed=SEED)
    for method, units in (("loci", [[lid] for lid in sorted(patterns)]), ("blocks", blocks),
                          ("families", [v for k, v in sorted(families.items())])):
        draws[method] = bootstrap(taxa, patterns, units)
    return dict(full_sample=full, taxa=taxa, families=dict(families),
                linkage=dict(max_gap_bp=GAP, blocks=blocks), bootstrap=draws,
                leave_one_family_out=tests, stability=stability(taxa, full, tests, draws),
                thresholds=dict(min_support_pct=THRESHOLD, min_families=MIN_FAMILIES,
                                min_common_unique=full["min_unique_loci"]))


def export(path, taxa, patterns, direct=None):
    with path.open("x", encoding="utf-8", newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(["locus_id", "genome_id", "state"] if direct is not None else ["locus_id", *taxa])
        for lid, pattern in sorted(patterns.items()):
            if direct is not None:
                for taxon, call in zip(taxa, pattern):
                    positive = PRESENT if taxon in direct[lid] else PROJECTED
                    write([lid, taxon, {"0": EMPTY, "1": positive, "?": "UNCALLABLE"}[call]])
            else:
                write([lid, *pattern])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True, help="alpha.7 evidence TSV")
    parser.add_argument("--output", type=Path, required=True, help="new JSON file")
    parser.add_argument("--matrix", type=Path, help="export filtered binary matrix to new TSV")
    parser.add_argument("--states", type=Path, help="export simplified tree replay input to new TSV")
    parser.add_argument("--exclude-family", action="append", default=[], metavar="NAME",
                        help="remove whole loci for this family before fitting (repeatable, "
                             "case insensitive, DNAREP1_DM always excluded)")
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.output, args.matrix, args.states) if p]
    if len(set(paths)) != len(paths) or any(p.exists() for p in paths):
        parser.error("use distinct, fresh output paths")
    try:
        digest = sha256(args.evidence)
        direct = {}
        taxa, patterns, groups, tracks, filters = read_evidence(args.evidence, direct, args.exclude_family)
        result = analyze(taxa, patterns, groups, tracks)
        if sha256(args.evidence) != digest:
            raise ValueError("evidence changed during analysis")
        result.update(evidence_sha256=digest, filtering=filters)
        if args.matrix:
            export(args.matrix, taxa, patterns)
        if args.states:
            export(args.states, taxa, patterns, direct)
        with args.output.open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2, sort_keys=True)
            f.write("\n")
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

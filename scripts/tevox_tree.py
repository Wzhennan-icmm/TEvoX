#!/usr/bin/env python3
"""Compare shared TE insertions and infer exploratory sample relationships."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from html import escape
from itertools import accumulate, combinations
import json
import math
import os
from pathlib import Path
import random
import re
import sys
from tempfile import TemporaryDirectory

import tevox_compatibility as compatibility
import tevox_nj as nj
import tevox_quartets as quartets


VERSION = "0.5.0-alpha.10"
PRESENT = "PRESENT_ANNOTATED"
PROJECTED = "PRESENT_UNANNOTATED"
EMPTY = "EMPTY_SITE_CONFIRMED"
AXES = ("technical_state", "biological_state", "annotation_state", "claim_type")
EXPECTED = {
    PRESENT: ("CALLABLE", "PRESENT", "MATCHED", "PRESENCE"),
    PROJECTED: ("CALLABLE", "PRESENT", "MISSING", "PRESENCE"),
    EMPTY: ("CALLABLE", "EMPTY", "NOT_APPLICABLE", "EMPTY_SITE"),
}
MISSING = {"STRUCTURAL_ALTERNATIVE", "FAMILY_OR_BOUNDARY_DISCORDANCE",
           "ASSEMBLY_GAP", "PROJECTION_AMBIGUOUS", "UNCALLABLE",
           "UNRESOLVED", "UNKNOWN", "?", "."}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def resolve_table(path):
    if path.suffix == ".tsv":
        gz = Path(str(path) + ".gz")
        if gz.is_file():
            if path.exists():
                raise ValueError(f"ambiguous plain/compressed table {path}")
            return gz
    return path


def classify(row, state, copies, annotated_only):
    if state not in EXPECTED and state not in MISSING:
        raise ValueError(f"unrecognized TE state {state!r}")
    claim = row.get("claimable", "true").lower()
    if claim not in ("true", "false"):
        raise ValueError("claimable must be true or false")
    if state in MISSING or claim != "true":
        return "?"
    if any(row.get(key, value) != value for key, value in zip(AXES, EXPECTED[state])):
        return "?"
    if copies is not None and (copies > 0) != (state == PRESENT):
        return "?"
    if state == PROJECTED and annotated_only:
        return "?"
    return "0" if state == EMPTY else "1"


def positive_keys(row, copies):
    """Only identical positive placements or reused members, never shared empties."""
    size = copies or 1
    if "member_ids" in row and row["member_ids"] != ".":
        ids = row["member_ids"].split(",") if size > 1 else [row["member_ids"]]
        if len(ids) != size:
            raise ValueError("ambiguous multicopy member IDs")
        for member in ids:
            yield ("member", member)
    if all(field in row and row[field] != "." for field in ("contig", "start", "end")):
        columns = [row[field].split(",") if size > 1 else [row[field]]
                   for field in ("contig", "start", "end")]
        if any(len(items) != size for items in columns):
            raise ValueError("inconsistent positive coordinates")
        for contig, start, end in zip(*columns):
            a, b = int(start), int(end)
            if a < 0 or b < a:
                raise ValueError("invalid positive coordinates")
            if b > a:
                yield ("interval", contig, a, b)


def load(path, args):
    cells = defaultdict(dict)
    owners, excluded = {}, {}
    genomes, schemas, multiple = set(), set(), set()
    stats = Counter()
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as fh:
        table = csv.DictReader(fh, delimiter="\t")
        fields = table.fieldnames or []
        states = {"state", "legacy_state"}.intersection(fields)
        if (len(set(fields)) != len(fields) or len(states) != 1
                or not {"locus_id", "genome_id"}.issubset(fields)):
            raise ValueError("expected a single states.tsv or instances.tsv with unique columns")
        state_key, = states
        for row in table:
            if None in row or None in row.values():
                raise ValueError(f"wrong field count at line {table.line_num}")
            locus, taxon = row["locus_id"], sys.intern(row["genome_id"])
            if (locus in ("", ".") or not locus.isprintable() or not taxon.isprintable()
                    or taxon in ("", ".", "locus_id", "genome_id")
                    or re.search(r"[\s\x00-\x1f\x7f()\[\],:;'\"]", taxon)):
                raise ValueError(f"missing or unsafe locus/tip label at line {table.line_num}")
            if taxon in cells[locus]:
                raise ValueError(f"duplicate locus/genome pair {locus}/{taxon}")
            if "schema_version" in row:
                schemas.add(row["schema_version"])
                if len(schemas) > 1 or not schemas <= {"1.2.0", "1.3.0"}:
                    raise ValueError("mixed or unsupported TEvoX schemas")
            genomes.add(taxon)
            copies = int(row["copy_count"]) if "copy_count" in row else None
            if copies is not None and copies < 0:
                raise ValueError("negative copy_count")
            if copies and copies > 1:
                multiple.add(locus)
            state = row[state_key]
            value = classify(row, state, copies, args.annotated_only)
            cells[locus][taxon] = value
            stats[state if value != "?" else "masked"] += 1
            if value == "1" and (not copies or copies == 1 or args.multicopy == "collapse"):
                for key in positive_keys(row, copies):
                    old = owners.setdefault((taxon, key), locus)
                    if old != locus:
                        excluded[old] = excluded[locus] = "REUSED_POSITIVE"
    if len(genomes) < 2:
        raise ValueError("at least two genomes are required")
    if args.outgroup and (args.outgroup not in genomes or len(genomes) < 3):
        raise ValueError("outgroup requires a named tip and at least three genomes")
    taxa = sorted(genomes)
    matrix = {}
    for locus, entries in cells.items():
        if args.multicopy == "exclude" and locus in multiple:
            excluded.setdefault(locus, "MULTICOPY")
        pattern = "".join(entries.get(g, "?") for g in taxa)
        if args.complete_only and "?" in pattern:
            excluded.setdefault(locus, "INCOMPLETE")
        if locus not in excluded:
            matrix[locus] = pattern
    qc = dict(input_loci=len(cells), input_rows=sum(stats.values()),
              input_call_counts=dict(stats), schema=next(iter(schemas), None),
              multicopy_loci=len(multiple), excluded_loci=dict(Counter(excluded.values())),
              unavailable_checks=sorted(set((*AXES, "claimable", "copy_count", "member_ids",
                                             "contig", "start", "end")) - set(fields)))
    return taxa, matrix, excluded, qc


def pair_counts(patterns, i, j, outgroup):
    counts = Counter()
    for pattern, count in patterns.items():
        a, b = pattern[i], pattern[j]
        if "?" in (a, b):
            counts["missing"] += count
            continue
        counts[a + b] += count
        if outgroup is not None and pattern[outgroup] == "0" and "1" in (a, b):
            counts["outgroup_union"] += count
            if a == b:
                counts["outgroup_shared"] += count
    return counts


def similarities(patterns, pairs, threshold):
    """Only a 1/1, 1/0 or 0/1 column can contribute to Jaccard similarity."""
    result = {}
    for pair, (i, j) in pairs.items():
        shared = different = 0
        for pattern, count in patterns.items():
            a, b = pattern[i], pattern[j]
            if a == "1" and b == "1":
                shared += count
            elif (a == "0" and b == "1") or (a == "1" and b == "0"):
                different += count
        if shared + different >= threshold:
            result[pair] = shared / (shared + different)
    return result


def evidence(taxa, patterns, scores):
    """An internal split needs at least two opposing calls on each side.

    A pattern compatible with multiple branches cannot select between them.
    The qualifying patterns for each branch must jointly cover every tip,
    so a sample missing at every distinguishing site is not placed by NJ ties.
    """
    lengths = nj.infer(taxa, {pair: 1 - s for pair, s in scores.items()})
    unique, covered = Counter(), defaultdict(set)
    if lengths:
        for pattern, count in patterns.items():
            if min(pattern.count("1"), pattern.count("0")) < 2:
                continue
            present = {g for g, state in zip(taxa, pattern) if state == "1"}
            empty = {g for g, state in zip(taxa, pattern) if state == "0"}
            matches = [s for s in lengths if (present <= s and empty.isdisjoint(s))
                       or (empty <= s and present.isdisjoint(s))]
            if len(matches) == 1:
                side, = matches
                unique[side] += count
                covered[side].update(present, empty)
    return {s: (unique[s], len(covered[s])) for s in lengths}


def supported_sides(branches, n):
    return {s for s, (_, covered) in branches.items() if covered == n}


def resample(patterns, rng):
    # Collapse identical patterns for storage only. Draw whole loci with
    # multiplicity, reusing the same sample for every pair in a replicate.
    keys = sorted(patterns)
    cumulative = list(accumulate(patterns[key] for key in keys))
    n = cumulative[-1]
    while True:
        sample = Counter()
        for start in range(0, n, 8192):
            sample.update(rng.choices(keys, cum_weights=cumulative, k=min(n - start, 8192)))
        yield sample


def analyse(taxa, matrix, args):
    patterns = Counter(matrix.values())
    pairs = {(taxa[i], taxa[j]): (i, j) for i, j in combinations(range(len(taxa)), 2)}
    scores = similarities(patterns, pairs, args.min_union)
    use_quartets = args.method == "quartet"
    use_compatibility = args.method in ("compatibility", "insertion")
    can_build = len(taxa) >= 3 and (use_quartets or use_compatibility or len(scores) == len(pairs))
    if use_compatibility:
        fit = compatibility.infer_insertion if args.method == "insertion" else compatibility.infer
        branches, diagnostics = fit(taxa, patterns)
        candidates = {s for s, data in branches.items() if data["eligible"]}
    elif use_quartets:
        coverage = args.quartet_coverage or "tips"
        branches, diagnostics = quartets.infer(taxa, patterns, args.min_quartet_votes, coverage)
        candidates = {key for key, value in branches.items() if value["eligible"]}
    else:
        branches = evidence(taxa, patterns, scores) if can_build else {}
        candidates = supported_sides(branches, len(taxa))
    draws = defaultdict(list)
    branch_hits = Counter()
    complete_draws = 0
    if patterns and args.bootstrap:
        samples = resample(patterns, random.Random(args.seed))
        for _ in range(args.bootstrap):
            sample = next(samples)
            bs = similarities(sample, pairs, args.min_union)
            for pair, value in bs.items():
                draws[pair].append(value)
            if use_compatibility:
                edges, diag = fit(taxa, sample)
                complete_draws += int(diag["informative_loci"] > 0)
                branch_hits.update(s for s, data in edges.items() if data["eligible"])
            elif use_quartets:
                # Recompute the votes and strict consensus within this resample.
                # Pairwise Jaccard scores are descriptive only in this mode.
                edges, diag = quartets.infer(taxa, sample, args.min_quartet_votes, coverage)
                complete_draws += int(diag["quartets_decisive"] > 0)
                branch_hits.update(s for s, data in edges.items() if data["eligible"])
            elif can_build and len(bs) == len(pairs):
                complete_draws += 1
                if candidates:
                    bs_branches = evidence(taxa, sample, bs)
                    branch_hits.update(supported_sides(bs_branches, len(taxa)))
    support = {s: 100 * branch_hits[s] / args.bootstrap for s in branches} if args.bootstrap else {}
    retained = {s for s in candidates if not args.bootstrap or support[s] >= args.min_support}
    if not use_quartets and not use_compatibility and len(scores) != len(pairs):
        status = "INSUFFICIENT_OVERLAP"
    elif len(taxa) == 2:
        status = "PAIR_ONLY"
    elif not retained:
        status = "UNRESOLVED"
    elif len(retained) < len(taxa) - 3:
        status = "PARTIALLY_RESOLVED"
    else:
        status = "RESOLVED"
    result = dict(status=status, taxa=taxa, matrix_loci=len(matrix),
                  informative_loci=sum(n for p, n in patterns.items()
                                       if min(p.count("0"), p.count("1")) >= 2),
                  scored_pairs=len(scores), total_pairs=len(pairs),
                  bootstrap_complete_trees=complete_draws, retained_splits=len(retained))
    if use_compatibility:
        result["informative_loci"] = diagnostics["informative_loci"]
        result["compatibility"] = diagnostics
        result["bootstrap_with_informative_loci"] = result.pop("bootstrap_complete_trees")
    if use_quartets:
        result["quartets"] = diagnostics
        result["bootstrap_with_decisive_quartets"] = result.pop("bootstrap_complete_trees")
    return result, patterns, pairs, scores, draws, branches, support, retained


def num(value):
    return "." if value is None else f"{value:.10g}"


def interval(values):
    if not values:
        return (None, None)
    values.sort()
    last = len(values) - 1
    return values[math.floor(.025 * last)], values[math.ceil(.975 * last)]


def pair_rows(taxa, patterns, pairs, scores, draws, args):
    yield ("genome_a", "genome_b", "shared", "a_only", "b_only", "both_empty",
           "not_comparable", "comparable", "union", "jaccard", "distance",
           "bootstrap_valid", "jaccard_low95", "jaccard_high95",
           "shared_outgroup_empty", "union_outgroup_empty", "status")
    out = taxa.index(args.outgroup) if args.outgroup else None
    for pair, (i, j) in pairs.items():
        polarized = out is not None and out not in (i, j)
        counts = pair_counts(patterns, i, j, out if polarized else None)
        union = counts["11"] + counts["01"] + counts["10"]
        score = scores.get(pair)
        ci = interval(draws[pair]) if score is not None else (None, None)
        yield (*pair, counts["11"], counts["10"], counts["01"], counts["00"],
               counts["missing"], union + counts["00"], union, num(score),
               num(1 - score if score is not None else None), len(draws[pair]),
               num(ci[0]), num(ci[1]), counts["outgroup_shared"] if polarized else ".",
               counts["outgroup_union"] if polarized else ".",
               "OK" if score is not None else "INSUFFICIENT_UNION")


def neighbor_rows(taxa, scores):
    """Descriptive nearest sampled tips. Never break an equality by tip name."""
    yield ("genome_id", "comparable_partners", "nearest", "jaccard", "status")
    by_tip = defaultdict(dict)
    for (a, b), score in scores.items():
        by_tip[a][b] = by_tip[b][a] = score
    for a in taxa:
        candidates = by_tip[a]
        if len(candidates) < 2:
            yield (a, len(candidates), ".", ".", "INSUFFICIENT_COMPARISONS")
            continue
        maximum = max(candidates.values())
        if not maximum:
            yield (a, len(candidates), ".", ".", "NO_SHARED_INSERTIONS")
            continue
        partners = sorted(g for g in candidates if candidates[g] == maximum)
        yield (a, len(candidates), ",".join(partners), num(maximum),
               "UNIQUE" if len(partners) == 1 else "TIED")


def split_rows(taxa, branches, support, retained):
    yield ("side_a", "side_b", "unique_loci", "covered_tips", "bootstrap_pct", "retained", "reason")
    for side in sorted(branches, key=lambda s: tuple(sorted(s))):
        count, covered = branches[side]
        reason = ("NO_UNIQUE_PATTERN" if not count else
                  "INCOMPLETE_TIP_SUPPORT" if covered < len(taxa) else
                  "LOW_SUPPORT" if side not in retained else "RETAINED")
        yield (",".join(sorted(side)), ",".join(sorted(set(taxa) - side)),
               count, covered, num(support.get(side)), str(side in retained).lower(), reason)


def compatibility_rows(taxa, branches, support, retained):
    yield ("side_a", "side_b", "min_unique_loci", "bootstrap_pct", "retained", "reason")
    for side in sorted(branches, key=lambda s: tuple(sorted(s))):
        row = branches[side]
        reason = ("FEW_UNIQUE_LOCI" if not row["eligible"] else
                  "LOW_SUPPORT" if side not in retained else "RETAINED")
        yield (",".join(sorted(side)), ",".join(sorted(set(taxa) - side)), row["unique_loci"],
               num(support.get(side)), str(side in retained).lower(), reason)


def vote_rows(rows):
    yield ("a", "b", "c", "d", "ab_cd", "ac_bd", "ad_bc", "winner", "status")
    for row in rows:
        yield (*row["taxa"], row["ab_cd"], row["ac_bd"], row["ad_bc"],
               row["winner"] or ".", row["status"])


def quartet_split_rows(taxa, branches, support, retained, groups=False):
    yield ("side_a", "side_b", "local_quartets", "supporting_quartets", "conflicting_quartets",
           "covered_tips", *(("covered_groups", "total_groups") if groups else ()),
           "bootstrap_pct", "retained", "reason")
    for side in sorted(branches, key=lambda s: tuple(sorted(s))):
        row = branches[side]
        reason = (row["reason"] if not row["eligible"] else
                  "LOW_SUPPORT" if side not in retained else "RETAINED")
        yield (",".join(sorted(side)), ",".join(sorted(set(taxa) - side)),
               row["total"], row["votes"], row["conflicts"], row["covered_tips"],
               *((row["covered_groups"], row["total_groups"]) if groups else ()),
               num(support.get(side)), str(side in retained).lower(), reason)


def tree_svg(taxa, splits, support, outgroup):
    """Draw the same collapsed topology as Newick, without a time scale."""
    root, children = nj.hierarchy(taxa, splits, outgroup)
    depth, tips, stack = {root: 0}, [], [root]
    while stack:
        node = stack.pop()
        if node not in children:
            tips.append(node)
        else:
            for child in reversed(children[node]):
                depth[child] = depth[node] + 1
                stack.append(child)
    step = max(96, 460 // max(depth.values()))
    x = {clade: 44 + step * level for clade, level in depth.items()}
    y = {leaf: 113 + 42 * i for i, leaf in enumerate(tips)}
    label_x = max(x.values()) + 27
    width = max(760, label_x + 17 * max(map(len, taxa)) + 65)
    height = max(y.values()) + 82
    subtitle = f"Outgroup · {escape(outgroup)}" if outgroup else "Unrooted · display order only"
    caption = "Internal labels · locus bootstrap (%)" if support else "No branch support labels"
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
           f'width="{width}" height="{height}" font-family="sans-serif" fill="#153544">',
           '<title>TEvoX shared insertion topology</title>',
           '<rect width="100%" height="100%" fill="#f7faf9"/>',
           '<rect x="28" y="23" width="5" height="45" fill="#087d71"/>',
           '<text x="47" y="41" font-size="21" font-weight="bold">TEvoX · Shared insertions</text>',
           f'<text x="47" y="65" font-size="14">{subtitle} · {len(splits)} retained splits</text>']
    for parent, nodes in children.items():
        top, bottom = y[nodes[0]], y[nodes[-1]]
        y[parent] = (top + bottom) / 2
        svg.append(f'<path d="M{x[parent]} {top}V{bottom}" stroke="#245c65" stroke-width="2"/>')
        for node in nodes:
            svg.append(f'<path d="M{x[parent]} {y[node]}H{x[node]}" stroke="#245c65" stroke-width="2"/>')
            pct = support.get(node, support.get(root - node))
            if pct is not None:
                center = (x[parent] + x[node]) / 2
                svg.append(f'<text x="{center}" y="{y[node]-6}" text-anchor="middle" '
                           f'font-size="13" fill="#007467">{pct:.1f}%</text>')
    for leaf in tips:
        name, = leaf
        color = "#ab5f25" if name == outgroup else "#087d71"
        svg.extend([f'<path d="M{x[leaf]} {y[leaf]}H{label_x-9}" stroke="#a5b6b4" stroke-dasharray="3 4"/>',
                    f'<circle cx="{x[leaf]}" cy="{y[leaf]}" r="4" fill="{color}"/>',
                    f'<text x="{label_x}" y="{y[leaf]+5}" font-size="16">{escape(name)}</text>'])
    svg.extend([f'<text x="44" y="{height-25}" font-size="13" fill="#486570">'
                f'{caption} · Branch lengths are schematic</text>', '</svg>'])
    return "\n".join(svg) + "\n"


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        csv.writer(out, delimiter="\t", lineterminator="\n").writerows(rows)


def square(taxa, scores):
    yield ("genome_id", *taxa)
    for a in taxa:
        row = [a]
        for b in taxa:
            value = scores.get(tuple(sorted((a, b))))
            row.append("0" if a == b else num(1 - value if value is not None else None))
        yield row


def run(args):
    source = resolve_table(args.states)
    prefix = args.output
    prefix.parent.mkdir(parents=True, exist_ok=True)
    suffixes = (".matrix.tsv", ".excluded.tsv", ".pairs.tsv", ".distances.tsv",
                ".neighbors.tsv", ".splits.tsv", ".quartets.tsv", ".tree.nwk", ".tree.svg", ".tree.json")
    paths = {suffix: Path(str(prefix) + suffix) for suffix in suffixes}
    # A missing new tree should never be mistaken for a successful older tree.
    for path in paths.values():
        if path.exists() or path.is_symlink():
            raise ValueError(f"output already exists, choose a fresh prefix ({path})")
    before = sha256(source)
    taxa, matrix, excluded, qc = load(source, args)
    if sha256(source) != before:
        raise ValueError("input changed while reading")
    (report, patterns, pairs, scores, draws, branches,
     support, retained) = analyse(taxa, matrix, args)
    method = {"quartet": "MAXIMUM_QUARTET_AGREEMENT", "compatibility": "MAXIMUM_COMPATIBILITY",
              "insertion": "INSERTION_COMPATIBILITY", "jaccard": "JACCARD_NEIGHBOR_JOINING"}[args.method]
    report.update(version=VERSION, method=method, input_sha256=before,
                  input_qc=qc, options={k: v for k, v in vars(args).items()
                                       if k not in {"states", "output"} and (k != "quartet_coverage" or v is not None)})
    with TemporaryDirectory(dir=prefix.parent) as tmp:
        staged = {key: Path(tmp) / ("out" + key) for key in paths}
        write_table(staged[".pairs.tsv"], pair_rows(taxa, patterns, pairs, scores, draws, args))
        write_table(staged[".distances.tsv"], square(taxa, scores))
        write_table(staged[".neighbors.tsv"], neighbor_rows(taxa, scores))
        if args.method == "quartet":
            rows = quartet_split_rows(taxa, branches, support, retained,
                                      groups=args.quartet_coverage == "groups")
            write_table(staged[".quartets.tsv"], vote_rows(report["quartets"].pop("quartet_votes")))
        elif args.method in ("compatibility", "insertion"):
            rows = compatibility_rows(taxa, branches, support, retained)
        else:
            rows = split_rows(taxa, branches, support, retained)
        write_table(staged[".splits.tsv"], rows)
        with staged[".matrix.tsv"].open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(("locus_id", *taxa))
            writer.writerows((locus, *matrix[locus]) for locus in sorted(matrix))
        write_table(staged[".excluded.tsv"], [("locus_id", "reason"), *sorted(excluded.items())])
        if len(taxa) >= 3 and report["status"] != "INSUFFICIENT_OVERLAP":
            text = nj.newick(taxa, retained, support, args.outgroup)
            staged[".tree.nwk"].write_text(text + "\n", encoding="utf-8")
            svg = tree_svg(taxa, retained, support, args.outgroup)
            staged[".tree.svg"].write_text(svg, encoding="utf-8")
        report["output_sha256"] = {key: sha256(path) for key, path in staged.items() if path.exists()}
        staged[".tree.json"].write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
        for key, path in staged.items():
            if path.exists():
                os.link(path, paths[key])  # never overwrite a competing run, marker last
    if qc["unavailable_checks"]:
        print("tevox-tree: checks unavailable for columns " + ", ".join(qc["unavailable_checks"]),
              file=sys.stderr)
    print(f"TEvoX tree {report['status']} · {len(taxa)} tips, {len(matrix)} retained loci, "
          f"{len(scores)}/{len(pairs)} pairs scored, {len(retained)} internal splits.")
    if len(taxa) == 2 and scores:
        print(f"Shared-insertion Jaccard = {num(next(iter(scores.values())))}. "
              "Two tips alone cannot establish relative relatedness.")
    if report["status"] == "INSUFFICIENT_OVERLAP":
        print("tevox-tree: no tree written because some pairs lack comparable insertions.",
              file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", action="version", version="tevox-tree " + VERSION)
    ap.add_argument("--states", required=True, type=Path,
                    help="one joint TEvoX states.tsv or instances.tsv, optionally gzip-compressed")
    ap.add_argument("-o", "--output", required=True, type=Path, help="fresh output prefix")
    ap.add_argument("--method", choices=("jaccard", "quartet", "compatibility", "insertion"), default="jaccard",
                    help="neighbor joining (default), quartet agreement (4-12 tips), or compatibility with symmetric or polarized insertion states (4-7 tips)")
    ap.add_argument("--quartet-coverage", choices=("tips", "groups"),
                    help="require local support across all tips (default) or adjacent groups")
    ap.add_argument("--min-quartet-votes", type=int,
                    help="minimum loci for the winning 2:2 pattern per quartet (3)")
    ap.add_argument("--outgroup", help="root on this tip and count shared insertions absent there")
    ap.add_argument("--bootstrap", type=int, default=200, help="locus resamples (200, 0 disables)")
    ap.add_argument("--seed", type=int, default=17, help="bootstrap seed (17)")
    ap.add_argument("--min-support", type=float, default=None,
                    help="collapse splits below this bootstrap percentage (70 if enabled)")
    ap.add_argument("--min-union", type=int, default=1,
                    help="minimum comparable loci with at least one insertion per pair (1)")
    ap.add_argument("--multicopy", choices=("exclude", "collapse"), default="exclude",
                    help="exclude multi-copy loci (default), or count once")
    ap.add_argument("--annotated-only", action="store_true",
                    help="mask unannotated sequence presence as missing")
    ap.add_argument("--complete-only", action="store_true", help="exclude loci with any missing data")
    args = ap.parse_args()
    if args.quartet_coverage and args.method != "quartet":
        ap.error("--quartet-coverage requires --method quartet")
    if args.min_quartet_votes is not None:
        if args.min_quartet_votes < 1 or args.method != "quartet":
            ap.error("--min-quartet-votes requires --method quartet and must be positive")
    elif args.method == "quartet":
        args.min_quartet_votes = 3
    if args.min_union < 1 or args.bootstrap < 0:
        ap.error("min-union must be positive and bootstrap must be non-negative")
    if args.min_support is None:
        args.min_support = 70.0 if args.bootstrap else 0.0
    if not 0 <= args.min_support <= 100 or (not args.bootstrap and args.min_support):
        ap.error("support must be in [0,100] and requires bootstrapping if positive")
    try:
        run(args)
    except (OSError, ValueError, csv.Error, EOFError) as exc:
        print(f"tevox-tree: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

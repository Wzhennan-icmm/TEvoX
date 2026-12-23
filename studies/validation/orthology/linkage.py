#!/usr/bin/env python3
"""Block bootstrap and leave-one-family-out sensitivity of insertion consensus."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts"))
from tevox_compatibility import infer_insertion
from tevox_tree import PRESENT, classify, sha256

GAP = 50_000
REPLICATES = 2_000
SEED = 41


def informative(path):
    patterns = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        lines = csv.reader(f, delimiter="\t")
        label, *taxa = next(lines)
        if label != "locus_id" or len(set(taxa)) != len(taxa):
            raise ValueError(f"invalid matrix header in {path}")
        for locus, *values in lines:
            if len(values) != len(taxa) or set(values) - {"0", "1", "?"} or locus in patterns:
                raise ValueError(f"invalid or duplicate locus {locus}")
            if values.count("1") >= 2 and "0" in values:
                patterns[locus] = "".join(values)
    if not patterns:
        raise ValueError("no informative insertion loci")
    return taxa, patterns


def direct_members(path, taxa, patterns):
    """Use only directly annotated presences. Check the matrix against its states."""
    members = defaultdict(dict)
    seen = set()
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        lines = csv.reader(f, delimiter="\t")
        header = next(lines)
        i = header.index("locus_id")
        for values in lines:
            locus = values[i]
            if locus not in patterns:
                continue
            row = dict(zip(header, values))
            taxon = row["genome_id"]
            copies, state = int(row["copy_count"]), row["state"]
            if ((locus, taxon) in seen or taxon not in taxa
                    or classify(row, state, copies, False) != patterns[locus][taxa.index(taxon)]):
                raise ValueError(f"inconsistent states and matrix at {locus}/{taxon}")
            seen.add((locus, taxon))
            if state != PRESENT or patterns[locus][taxa.index(taxon)] != "1":
                continue
            fields = [row[k].split(",") for k in ("member_ids", "contig", "start", "end")]
            if copies < 1 or any(len(x) != copies for x in fields):
                raise ValueError(f"invalid direct annotation at {locus}/{taxon}")
            for name, c, a, b in zip(*fields):
                if name in members[taxon]:
                    raise ValueError(f"reused member {taxon}/{name}")
                members[taxon][name] = (locus, c, int(a), int(b))
    if len(seen) != len(taxa) * len(patterns):
        raise ValueError("incomplete states for informative loci")
    return members


def annotations(manifest, members, patterns):
    """Join BED records by sample and member, guarding against annotation drift."""
    by_contig, families = defaultdict(list), defaultdict(set)
    with manifest.open(encoding="utf-8-sig") as f:
        reader = csv.DictReader((s for s in f if not s.startswith("#")), delimiter="\t")
        for row in reader:
            taxon = row["genome_id"]
            if taxon not in members:
                continue
            with (manifest.parent / row["te_annotation"]).open(encoding="utf-8-sig") as bed:
                for line in bed:
                    if not line.strip() or line.startswith("#"):
                        continue
                    c, a, b, name, _, _, family = line.rstrip("\r\n").split("\t")[:7]
                    if name not in members[taxon]:
                        continue
                    locus, contig, start, end = members[taxon][name]
                    if (c, int(a), int(b)) != (contig, start, end) or family in ("", "."):
                        raise ValueError(f"invalid BED match at {taxon}/{name}")
                    by_contig[taxon, c].append((start, end, locus))
                    families[family].add(locus)
                    del members[taxon][name]
    if any(members.values()) or set().union(*families.values()) != set(patterns):
        raise ValueError("missing BED annotation for one or more informative loci")
    return by_contig, families


def components(loci, by_contig):
    """Connect gaps <= GAP in any species, including chains across species."""
    parent = {key: key for key in loci}

    def root(key):
        while key != parent[key]:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    for intervals in by_contig.values():
        far, previous = -1, None
        for start, end, locus in sorted(intervals):
            if previous is not None and start <= far + GAP:
                parent[root(locus)] = root(previous)
            if end > far:
                far, previous = end, locus
    groups = defaultdict(list)
    for key in sorted(loci):
        groups[root(key)].append(key)
    return sorted(groups.values())


def consensus(taxa, patterns):
    """Each returned branch occurs in every optimal unrooted topology."""
    branches, stats = infer_insertion(taxa, patterns)
    accepted = {",".join(sorted(side)) for side, row in branches.items() if row["eligible"]}
    counts = {",".join(sorted(side)): row["unique_loci"] for side, row in branches.items()}
    return accepted, counts, stats


def bootstrap(taxa, patterns, blocks, full):
    rng = random.Random(SEED)
    units = [[patterns[locus] for locus in block] for block in blocks]
    hits = Counter()
    sizes = []
    for _ in range(REPLICATES):
        sample = Counter(pat for unit in rng.choices(units, k=len(units)) for pat in unit)
        eligible, _, stats = consensus(taxa, sample)
        hits.update(eligible)
        sizes.append(stats["informative_loci"])
    return dict(units=len(units), min_loci=min(sizes), max_loci=max(sizes),
                eligible_replicates={key: hits[key] for key in sorted(full | hits.keys())},
                support_pct={key: 100 * hits[key] / REPLICATES for key in sorted(full)})


def leave_one_out(taxa, patterns, families, full):
    results = {}
    for family, loci in sorted(families.items()):
        kept = Counter(p for locus, p in patterns.items() if locus not in loci)
        eligible, counts, stats = consensus(taxa, kept)
        results[family] = dict(removed_loci=len(loci), optimal_trees=stats["optimal_trees"],
                               consensus_min_unique_loci=counts, eligible=sorted(eligible),
                               lost=sorted(full-eligible), gained=sorted(eligible-full))
    changed = [name for name, result in results.items() if result["lost"] or result["gained"]]
    return dict(families=len(families), changed=changed, results=results)


def audit(matrix, states, manifest):
    taxa, patterns = informative(matrix)
    members = direct_members(states, taxa, patterns)
    by_contig, families = annotations(manifest, members, patterns)
    blocks = components(patterns, by_contig)
    full, counts, stats = consensus(taxa, Counter(patterns.values()))
    return dict(taxa=taxa, matrix_sha256=sha256(matrix),
                full_sample=dict(eligible=sorted(full), consensus_min_unique_loci=counts, **stats),
                linkage=dict(max_gap_bp=GAP, block_sizes=dict(Counter(map(len, blocks))),
                             linked_loci=[b for b in blocks if len(b) > 1]),
                bootstrap=dict(seed=SEED, replicates=REPLICATES,
                               blocks=bootstrap(taxa, patterns, blocks, full),
                               loci=bootstrap(taxa, patterns, [[k] for k in sorted(patterns)], full)),
                leave_one_family_out=leave_one_out(taxa, patterns, families, full))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("matrix", "states", "manifest", "output"):
        parser.add_argument("--" + field, type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.matrix, args.states, args.manifest)
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")

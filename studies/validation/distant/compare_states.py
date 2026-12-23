#!/usr/bin/env python3
"""Compare native TEvoX state tables without using a tree or matching generated IDs.

A cell is (one locus, one genome). Compare calls only at identical sets of
(genome, annotation ID) members. Report changes in grouping separately.
The smaller 'both_retained' comparison also excludes loci filtered by either
run's default multicopy and positive-placement reuse checks. No count measures
accuracy without an independent standard.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

ANNOTATED, PROJECTED, EMPTY, UNKNOWN = "PRESENT_ANNOTATED", "PRESENT_UNANNOTATED", "EMPTY_SITE_CONFIRMED", "UNKNOWN"
KINDS = ANNOTATED, PROJECTED, EMPTY, UNKNOWN
AXES = "technical_state biological_state annotation_state claim_type".split()
EXPECTED = {
    ANNOTATED: ("CALLABLE", "PRESENT", "MATCHED", "PRESENCE"),
    PROJECTED: ("CALLABLE", "PRESENT", "MISSING", "PRESENCE"),
    EMPTY: ("CALLABLE", "EMPTY", "NOT_APPLICABLE", "EMPTY_SITE"),
}
MASKED = {"STRUCTURAL_ALTERNATIVE", "FAMILY_OR_BOUNDARY_DISCORDANCE", "ASSEMBLY_GAP",
          "PROJECTION_AMBIGUOUS", "UNCALLABLE", "UNRESOLVED", "UNKNOWN", "?", "."}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify(row):
    state, claim = row["state"], row.get("claimable", "true").lower()
    if claim not in ("true", "false") or state not in EXPECTED and state not in MASKED:
        raise ValueError(f"invalid state or claimability at {row['locus_id']}/{row['genome_id']}")
    if claim != "true" or state in MASKED:
        return UNKNOWN
    if any(row.get(k, v) != v for k, v in zip(AXES, EXPECTED[state])):
        return UNKNOWN
    return sys.intern(state)


class Run:
    def __init__(self, path):
        self.calls, self.members, self.owner = {}, defaultdict(list), {}
        self.coords, self.positions, self.excluded = {}, {}, {}
        genomes, seen = set(), {}
        needed = {"locus_id", "genome_id", "state", "copy_count", "member_ids", "contig", "start", "end"}
        op = gzip.open if path.suffix == ".gz" else open
        with op(path, "rt", encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            headers = reader.fieldnames or []
            if len(set(headers)) != len(headers) or not needed.issubset(headers):
                raise ValueError(f"{path}: missing or duplicate state columns")
            for row in reader:
                if None in row or None in row.values():
                    raise ValueError(f"{path}:{reader.line_num}: malformed row")
                locus, g = row["locus_id"], sys.intern(row["genome_id"])
                cells = self.calls.setdefault(locus, {})
                if locus in ("", ".") or g in ("", ".") or g in cells:
                    raise ValueError(f"{path}:{reader.line_num}: invalid or repeated locus/genome pair")
                genomes.add(g)
                n, ids = int(row["copy_count"]), row["member_ids"]
                if n < 0 or (n > 0) != (ids != ".") or (n > 0) != (row["state"] == ANNOTATED):
                    raise ValueError(f"{path}:{reader.line_num}: inconsistent annotation members")
                kind = cells[g] = classify(row)
                if n > 1:
                    self.excluded[locus] = "MULTICOPY"
                if not n and kind == UNKNOWN:
                    continue
                parts = [row[k].split(",") if n > 1 else [row[k]]
                         for k in ("member_ids", "contig", "start", "end")]
                if any(len(col) != max(1, n) for col in parts):
                    raise ValueError(f"{path}:{reader.line_num}: inconsistent member list")
                for name, chrom, start, end in zip(*parts):
                    a, b = int(start), int(end)
                    if chrom in ("", ".") or not 0 <= a <= b:
                        raise ValueError(f"{path}:{reader.line_num}: invalid position")
                    interval = (sys.intern(chrom), a, b)
                    if n:
                        key = (g, name)
                        if name in ("", ".") or key in self.owner:
                            raise ValueError(f"{path}:{reader.line_num}: empty or reused annotation {key}")
                        self.owner[key] = locus
                        self.members[locus].append(key)
                        self.coords[key] = interval
                    else:
                        self.positions[locus, g] = interval
                    if n <= 1 and kind in (ANNOTATED, PROJECTED) and b > a:
                        old = seen.setdefault((g, interval), locus)
                        if old != locus:
                            self.excluded[old] = self.excluded[locus] = "REUSED_POSITIVE"
        self.genomes = sorted(genomes)
        if not self.calls or len(self.members) != len(self.calls):
            raise ValueError(f"{path}: empty or memberless locus")
        if any(len(cells) != len(genomes) for cells in self.calls.values()):
            raise ValueError(f"{path}: expected a full native locus-by-genome grid")
        self.sha = digest(path)

    def summary(self):
        summary = dict(sha256=self.sha, annotation_members=len(self.owner), loci=len(self.calls),
                       excluded_loci=Counter(self.excluded.values()),
                       retained_loci=len(self.calls) - len(self.excluded))
        for name, retained in [("all", False), ("retained", True)]:
            counts = Counter()
            informative = 0
            for locus, cells in self.calls.items():
                if retained and locus in self.excluded:
                    continue
                c = Counter(cells.values())
                counts.update(c)
                informative += c[ANNOTATED] + c[PROJECTED] >= 2 and c[EMPTY] >= 2
            summary[name] = dict(cells={k: counts[k] for k in KINDS}, informative_loci=informative)
        return summary


def components(old, new):
    """Bipartite overlap components separate true splits and merges from rewiring."""
    runs = (old, new)
    seen = (set(), set())
    for i, run in enumerate(runs):
        for locus in run.calls:
            if locus in seen[i]:
                continue
            groups = ([], [])
            pending = [(i, locus)]
            while pending:
                direction, item = pending.pop()
                if item in seen[direction]:
                    continue
                groups[direction].append(item)
                seen[direction].add(item)
                other = 1 - direction
                for key in runs[direction].members[item]:
                    peer = runs[other].owner.get(key)
                    if peer is not None and peer not in seen[other]:
                        pending.append((other, peer))
            a, b = groups
            if not a or not b:
                kind = "old_only" if a else "new_only"
            elif len(a) == len(b) == 1:
                same = set(old.members[a[0]]) == set(new.members[b[0]])
                kind = "exact" if same else "changed_members"
            elif len(a) > 1 and len(b) > 1:
                kind = "many_to_many"
            else:
                kind = "merge" if len(a) > 1 else "split"
            yield kind, a, b


def transitions():
    return dict(loci=0, cells=0, retained_calls=Counter(), newly_called=Counter(),
                lost_to_unknown=Counter(), presence_empty_flips=0, position_changes=Counter(),
                cell_transitions=Counter(), by_genome=defaultdict(Counter))


def compare_cells(report, old, new, a, b):
    report["loci"] += 1
    for g in old.genomes:
        before, after = old.calls[a][g], new.calls[b][g]
        transition = before + " -> " + after
        report["cells"] += 1
        report["cell_transitions"][transition] += 1
        report["by_genome"][g][transition] += 1
        if before == after:
            if before != UNKNOWN:
                report["retained_calls"][before] += 1
            if before in (PROJECTED, EMPTY) and old.positions[a, g] != new.positions[b, g]:
                report["position_changes"][before] += 1
        elif before == UNKNOWN:
            report["newly_called"][after] += 1
        elif after == UNKNOWN:
            report["lost_to_unknown"][before] += 1
        elif EMPTY in (before, after):
            report["presence_empty_flips"] += 1


def compare(old, new):
    if old.genomes != new.genomes:
        raise ValueError("different genome sets")
    common = 0
    for key, pos in old.coords.items():
        if key in new.coords:
            if new.coords[key] != pos:
                raise ValueError(f"annotation {key} changed coordinates, not comparable")
            common += 1
    out = dict(genomes=old.genomes, old=old.summary(), new=new.summary(),
               members=dict(shared=common, removed=len(old.owner)-common, added=len(new.owner)-common),
               overlap_components={}, exact=transitions(), both_retained=transitions(),
               exact_locus_filter_transitions=Counter(),
               interpretation="Cell gains/losses use identical annotated-member sets only. "
               "UNKNOWN includes masked states. Both_retained requires default matrix inclusion "
               "in both runs. Changes are not per-site accuracy estimates.")
    for kind, aa, bb in components(old, new):
        if kind not in out["overlap_components"]:
            out["overlap_components"][kind] = dict(components=0, old_loci=0, new_loci=0,
                                                    old_cells=Counter(), new_cells=Counter())
        group = out["overlap_components"][kind]
        group["components"] += 1
        for label, run, loci in (("old", old, aa), ("new", new, bb)):
            group[label + "_loci"] += len(loci)
            for loc in loci:
                group[label + "_cells"].update(run.calls[loc].values())
        if kind == "exact":
            a, b = aa[0], bb[0]
            before = old.excluded.get(a, "RETAINED")
            after = new.excluded.get(b, "RETAINED")
            out["exact_locus_filter_transitions"][before + " -> " + after] += 1
            compare_cells(out["exact"], old, new, a, b)
            if before == after == "RETAINED":
                compare_cells(out["both_retained"], old, new, a, b)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--old", type=Path, required=True)
    ap.add_argument("--new", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    report = compare(Run(args.old), Run(args.new))
    with args.output.open("x") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print("exact", report["exact"]["loci"], "both_retained", report["both_retained"]["loci"])

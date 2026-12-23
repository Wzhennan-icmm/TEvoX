#!/usr/bin/env python3
"""Check fly probe locations against two held-out, single-hop UCSC chains."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path
import sys

# Reuse the previous validation procedure, independently of the inference code.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "distant"))
from check_chains import AMBIGUOUS, EXTRA, assess, project, windows

BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/liftOver/"
DIGESTS = {
    "droSec1": "a6fdf4093e717241cbdb245d9e7263faec9b7c72e138b7ccaefbd5dc85415c1b",
    "droSim1": "5e4ce83a57bd5fe1f79ce538948debb623b327f77f00b854143cc6d51f945065",
}
SOURCE = ["source_contig", "source_start", "source_end"]
REQUIRED = "source member target kind contig start end strand".split()
STATUSES = ("MATCH", "CONFLICT", "AMBIGUOUS", "UNAVAILABLE")


def verify(folder):
    paths = {}
    for sample, digest in DIGESTS.items():
        path = folder / f"dm6To{sample[0].upper()}{sample[1:]}.over.chain.gz"
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"missing or changed {path}, expected {BASE}{path.name} SHA256 {digest}")
        paths[sample] = path
    return paths


def members(manifest):
    """Restore source coordinates from the exact BEDs used in the probe run."""
    wanted = {"dm6", *DIGESTS}
    result = {}
    with manifest.open(encoding="utf-8-sig") as f:
        reader = csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t")
        for row in reader:
            genome = row["genome_id"]
            if genome not in wanted:
                continue
            if genome in result:
                raise ValueError(f"duplicate genome {genome}")
            bed = manifest.parent / row["te_annotation"]
            entries = result[genome] = {}
            with bed.open(encoding="utf-8-sig") as ann:
                for line in ann:
                    if line.startswith("#") or not line.strip():
                        continue
                    c, a, b, name = line.rstrip("\r\n").split("\t")[:4]
                    if name in entries or not c or not 0 <= int(a) < int(b):
                        raise ValueError(f"duplicate or invalid member {name} in {bed}")
                    entries[name] = (c, a, b)
    if result.keys() != wanted:
        raise ValueError(f"missing genomes in {manifest}: {sorted(wanted - result.keys())}")
    return result


def probes(path, annotations):
    rows, groups = [], defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        columns = reader.fieldnames or []
        if (len(set(columns)) != len(columns) or not set(REQUIRED) <= set(columns)
                or set(EXTRA).intersection(columns)):
            raise ValueError(f"missing, duplicate or conflicting columns in {path}")
        for i, row in enumerate(reader, 2):
            source, target = row["source"], row["target"]
            if not ((source == "dm6" and target in DIGESTS)
                    or (target == "dm6" and source in DIGESTS)):
                continue
            if (None in row or None in row.values() or row["strand"] not in ("+", "-")
                    or not row["contig"] or not 0 <= int(row["start"]) <= int(row["end"])
                    or row["member"] not in annotations[source]):
                raise ValueError(f"invalid probe or unknown member at {path}:{i}")
            for key, value in zip(SOURCE, annotations[source][row["member"]]):
                if row.setdefault(key, value) != value:
                    raise ValueError(f"source coordinate mismatch at {path}:{i}")
            rows.append(row)
            groups[source, target].append(row)
    return columns + [key for key in SOURCE if key not in columns] + EXTRA, rows, groups


class Identity:
    """The first coordinate system in the two-hop scorer is the source itself."""
    def get(self, key):
        return (*key, False)


def check_direction(path, source, target, rows):
    inverse = target == "dm6"
    wanted = defaultdict(set)
    for row in rows:
        for _, positions in windows(row):
            wanted[row["source_contig"]].update(positions)
    hits = project(path, wanted, inverse)
    # Test uniqueness at both ends on the raw alignment, without choosing
    # among multiple projections based on their distance to the prediction.
    wanted = defaultdict(set)
    for hit in hits.values():
        if hit is not AMBIGUOUS:
            wanted[hit[0]].add(hit[1])
    reverse = project(path, wanted, not inverse)
    for key, hit in hits.items():
        if hit is not AMBIGUOUS and reverse.get(hit[:2]) != (*key, hit[2]):
            hits[key] = AMBIGUOUS
    for row in rows:
        call = dict(row, target_contig=row["contig"], target_start=row["start"],
                    target_end=row["end"])
        row.update(assess(call, {source: Identity()}, {target: hits}))


def report(rows):
    print("scope", "tolerance", "total", *STATUSES, "comparable", "fraction_comparable",
          "fraction_matching_among_comparable", sep="\t")
    counts = defaultdict(Counter)
    for row in rows:
        for group in ("all", row["kind"], f'{row["source"]}->{row["target"]}'):
            for bp in (100, 500):
                counts[group, bp][row[f"chain_{bp}"]] += 1
    for (group, bp), c in sorted(counts.items()):
        n = sum(c.values())
        tested = c["MATCH"] + c["CONFLICT"]
        print(group, bp, n, *(c[key] for key in STATUSES), tested, f"{tested/n:.6f}",
              f"{c['MATCH']/tested:.6f}" if tested else ".", sep="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chains", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--probes", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    paths = verify(args.chains)
    columns, rows, groups = probes(args.probes, members(args.manifest))
    for (source, target), group in groups.items():
        check_direction(paths[target if source == "dm6" else source], source, target, group)
    with args.output.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report(rows)


if __name__ == "__main__":
    main()

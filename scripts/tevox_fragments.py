#!/usr/bin/env python3
"""Join adjacent BED8 fragments using insertion and consensus metadata."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
from typing import NamedTuple

VERSION = "0.5.0-alpha.10"
COLUMNS = ("genome_id", "member_id", "insertion_id", "consensus_start",
           "consensus_end", "consensus_length")
MANIFEST = ("genome_id", "fasta", "te_annotation")
LIMITS = dict(min_piece=20, max_gap=100, max_gap_difference=40,
              truncated_max_gap=40, truncated_max_difference=5)


class Match(NamedTuple):
    insertion: str
    start: int
    end: int
    length: int
    status: str


class Piece(NamedTuple):
    chrom: str
    start: int
    end: int
    name: str
    score: str
    strand: str
    family: str
    kind: str


def table(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = reader.fieldnames or []
        if not set(columns) <= set(header) or len(set(header)) != len(header):
            raise ValueError(f"{path}: expected unique columns including {', '.join(columns)}")
        for row in reader:
            if None in row or any(not value for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: missing field or extra column")
            yield row


def read_metadata(path):
    data = defaultdict(dict)
    for r in table(path, COLUMNS):
        genome, name, insertion = (r[k] for k in COLUMNS[:3])
        if name in data[genome]:
            raise ValueError(f"duplicate metadata for {genome}/{name}")
        status = r.get("id_status", "full")
        if insertion.lower() in (".", "0", "?", "na", "n/a", "unknown") or status == "missing":
            match = None
        else:
            start, end, length = (int(r[k]) for k in COLUMNS[3:])
            if not 0 <= start < end <= length or status not in ("full", "truncated"):
                raise ValueError(f"invalid consensus interval or id_status for {genome}/{name}")
            match = Match(insertion, start, end, length, status)
        data[genome][name] = match
    return data


def bed(path):
    pieces, names = [], set()
    with path.open(encoding="utf-8-sig") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            r = line.rstrip("\r\n").split("\t")
            if len(r) != 8 or not all(r) or r[3] in names or r[3] == ".":
                raise ValueError(f"{path}:{number}: expected BED8 with unique member ID")
            p = Piece(r[0], int(r[1]), int(r[2]), *r[3:])
            if not 0 <= p.start < p.end or p.strand not in ("+", "-", "."):
                raise ValueError(f"{path}:{number}: invalid coordinates or strand")
            pieces.append(p)
            names.add(p.name)
    if not pieces:
        raise ValueError(f"{path}: empty BED")
    pieces.sort()
    return pieces, names


def rejection(a, b, x, y):
    """All coordinates are half-open. Consensus always runs in repeat orientation."""
    if not x or not y:
        return "MISSING_METADATA"
    if x.insertion != y.insertion:
        return "DIFFERENT_INSERTION"
    if (a.family != b.family or a.kind != b.kind
            or a.family.lower() in (".", "unknown") or a.kind.lower() in (".", "unknown")
            or a.strand != b.strand or a.strand == "."):
        return "DIFFERENT_OR_UNKNOWN_REPEAT"
    if x.length != y.length:
        return "CONSENSUS_LENGTH"
    if min(a.end-a.start, b.end-b.start, x.end-x.start, y.end-y.start) < LIMITS["min_piece"]:
        return "SHORT_PIECE"
    gap = b.start-a.end
    delta = y.start-x.end if a.strand == "+" else x.start-y.end
    if gap < 0 or delta < 0:
        return "OVERLAP_OR_CONSENSUS_RESET"
    if max(gap, delta) > LIMITS["max_gap"] or abs(gap-delta) > LIMITS["max_gap_difference"]:
        return "GAP"
    # UCSC tables may retain only a single digit. Matching it has almost no
    # evidentiary weight. Require contiguous or nearly equidistant coordinates.
    if "truncated" in (x.status, y.status):
        if (max(gap, delta) > LIMITS["truncated_max_gap"]
                or (delta and abs(gap-delta) > LIMITS["truncated_max_difference"])):
            return "WEAK_ID"
    return None


def check_fasta(path, pieces, joins, counts):
    """Check coordinates and masked gaps, retaining only one needed contig at a time."""
    required, intervals = {}, defaultdict(list)
    for i, p in enumerate(pieces):
        required[p.chrom] = max(p.end, required.get(p.chrom, 0))
        if i in joins and p.end < pieces[i+1].start:
            intervals[p.chrom].append((p.end, pieces[i+1].start, i))

    def finish(chrom, size, bases):
        if chrom is None:
            return
        if size < required.pop(chrom, 0):
            raise ValueError(f"{path}: BED exceeds sequence {chrom}")
        for lo, hi, i in intervals.get(chrom, ()):
            if re.search(b"[^acgtACGT]", bases[lo:hi]):
                joins.remove(i)
                counts["ASSEMBLY_GAP"] += 1

    seen = set()
    chrom, size, bases = None, 0, None
    with path.open("rb") as f:
        for line in f:
            if line.startswith(b">"):
                finish(chrom, size, bases)
                header = line[1:].split()
                if not header or header[0] in seen:
                    raise ValueError(f"{path}: invalid or duplicate FASTA header")
                seen.add(header[0])
                chrom = header[0].decode()
                size, bases = 0, bytearray() if chrom in intervals else None
            elif line.strip():
                if chrom is None:
                    raise ValueError(f"{path}: sequence before FASTA header")
                seq = line.strip()
                size += len(seq)
                if bases is not None:
                    bases.extend(seq)
    finish(chrom, size, bases)
    if required:
        raise ValueError(f"{path}: missing contig {next(iter(required))}")


def combine(genome, fasta, annotation, meta, dest, members):
    pieces, names = bed(annotation)
    if set(meta) - names:
        raise ValueError(f"{genome}: metadata refers to absent BED members")
    joins, counts = set(), Counter()
    # An overlapping third annotation (including an enclosing repeat) vetoes
    # a join, even if it started many rows before this pair.
    past_end = 0
    for i in range(len(pieces)-1):
        a, b = pieces[i:i+2]
        if i == 0 or pieces[i-1].chrom != a.chrom:
            past_end = 0
        if a.chrom == b.chrom:
            c = pieces[i+2] if i+2 < len(pieces) else None
            if past_end > a.start or (c and c.chrom == b.chrom and c.start < b.end):
                reason = "OTHER_OVERLAP"
            else:
                reason = rejection(a, b, meta.get(a.name), meta.get(b.name))
            if reason:
                counts[reason] += 1
            else:
                joins.add(i)
        past_end = max(past_end, a.end)
    check_fasta(fasta, pieces, joins, counts)
    sizes = Counter()
    with dest.open("w", newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        first = 0
        for i, p in enumerate(pieces):
            if i in joins:
                continue
            group = pieces[first:i+1]
            first = i+1
            sizes[len(group)] += 1
            start = group[0]
            merged = start.name
            if len(group) > 1:
                merged += ".merged"
                if merged in names:
                    raise ValueError(f"{genome}: merged ID collides with {merged}")
            write.writerow(start._replace(end=p.end, name=merged))
            for member in group:
                m = meta.get(member.name)
                members.writerow((genome, member.name, merged, len(group), member.chrom, member.start,
                                  member.end, member.strand, member.family, member.kind,
                                  *(m or (".", ".", ".", ".", "missing"))))
    return dict(input=len(pieces), output=sum(sizes.values()), joined_boundaries=len(joins),
                group_sizes=sizes, rejections=counts)


def run(manifest, metadata, output):
    rows = list(table(manifest, MANIFEST))
    ids = {r["genome_id"] for r in rows}
    if not rows or len(ids) != len(rows) or any(
            not re.fullmatch(r"[A-Za-z0-9_.-]+", g) or g in (".", "..") for g in ids):
        raise ValueError("invalid or duplicate genome ID")
    data = read_metadata(metadata)
    if set(data) - ids or not data:
        raise ValueError("empty metadata or unknown genome ID")
    output.mkdir(parents=True)
    summary = {}
    with (output / "members.tsv").open("w", newline="") as f:
        members = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        members.writerow(("genome_id", "member_id", "merged_id", "group_size", "contig",
                          "start", "end", "strand", "family", "class", *COLUMNS[2:], "id_status"))
        for row in rows:
            g = row["genome_id"]
            fasta = (manifest.parent / row["fasta"]).resolve(strict=True)
            annotation = (manifest.parent / row["te_annotation"]).resolve(strict=True)
            dest = output / (g + ".bed")
            summary[g] = combine(g, fasta, annotation, data.pop(g, {}), dest, members)
            row.update(fasta=str(fasta), te_annotation=dest.name)
            print(g, summary[g]["input"], "->", summary[g]["output"], flush=True)
    (output / "summary.json").write_text(json.dumps(
        dict(version=VERSION, limits=LIMITS, genomes=summary), indent=2, sort_keys=True)+"\n")
    with (output / "genomes.tsv").open("w", newline="") as f:
        fields = MANIFEST + (("max_locus_copies",) if "max_locus_copies" in rows[0] else ())
        writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n",
                                quoting=csv.QUOTE_NONE, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(prog="tevox-fragments", description=__doc__)
    p.add_argument("--version", action="version", version="%(prog)s "+VERSION)
    p.add_argument("--manifest", type=Path, required=True, help="genomes.tsv referencing BED8 annotations")
    p.add_argument("--metadata", type=Path, required=True, help="TSV with "+", ".join(COLUMNS)
                   + " (zero-based half-open consensus) and optional id_status: full, truncated, missing")
    p.add_argument("--output", type=Path, required=True, help="new output directory")
    args = p.parse_args()
    try:
        run(args.manifest, args.metadata, args.output)
    except (ValueError, OSError, csv.Error) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()

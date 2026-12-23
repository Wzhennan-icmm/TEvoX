#!/usr/bin/env python3
"""Post hoc two-flank placement audit of the 728 original droAna2 additions."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

TARGET = "droAna2"
KINDS = {"EMPTY_SITE_CONFIRMED": "empty", "PRESENT_UNANNOTATED": "unannotated"}
FLAGS = "-x asm20 -k11 -w5 -m30 -n3 -s40 -p0.5 -N5 -c --eqx".split()
FLANK = 1000


def rows(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def locate(prod, states):
    changes = {}
    for row in rows(prod / "changes.tsv"):
        if row["genome_id"] == TARGET:
            locus = row["locus_id"]
            if locus in changes:
                raise ValueError(f"duplicate change {locus}")
            changes[locus] = row
    if Counter(r["state"] for r in changes.values()) != {
            "EMPTY_SITE_CONFIRMED": 151, "PRESENT_UNANNOTATED": 577}:
        raise ValueError("unexpected study cohort")
    probes, sources, missing = {}, defaultdict(list), set()
    for r in rows(prod / "probes.tsv.gz"):
        if r["target"] == TARGET:
            key = r["source"], r["member"]
            if key in probes:
                raise ValueError(f"duplicate source {key}")
            probes[key] = r
    with gzip.open(states, "rt") as f:
        head = f.readline().rstrip().split("\t")
        for line in f:
            lid = line.partition("\t")[0]
            if lid not in changes:
                continue
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            g = r["genome_id"]
            if g == TARGET:
                if (r["state"], r["claimability_reason"]) != ("UNCALLABLE", "NO_SPANNING_ALIGNMENT"):
                    raise ValueError(f"unexpected original state for {lid}")
                missing.add(lid)
            if (r["state"], r["copy_count"], r["claimable"]) != ("PRESENT_ANNOTATED", "1", "true"):
                continue
            member = r["member_ids"]
            p = probes.get((g, member))
            if not p:
                continue
            c = changes[lid]
            if p["kind"] != KINDS[c["state"]] or any(
                    c[k] != p[k] for k in ("contig", "start", "end")):
                continue
            sources[lid].append((p["strand"], g, member, r["contig"], r["start"], r["end"]))
    if missing != set(changes) or sources.keys() != changes.keys():
        raise ValueError("incomplete correspondence with graph or chosen probes")
    selected = []
    for i, (lid, c) in enumerate(changes.items(), 1):
        # Match the production strand tie-break on identical endpoints.
        # Identical observations from several sources get one fixed vote.
        strand, g, member, chrom, a, b = min(sources[lid])
        selected.append(dict(query=f"q{i}", **c, strand=strand, source=g, member=member,
                             source_contig=chrom, source_start=a, source_end=b,
                             exact_sources=len(sources[lid])))
    return selected


def extract(info, source_rows, stream, span=FLANK, inset=0):
    wanted = {r["member"]: r for r in source_rows}
    if len(wanted) != len(source_rows):
        raise ValueError("reused member")
    requests = defaultdict(list)
    with info["bed"].open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if row[3] in wanted:
                r = wanted.pop(row[3])
                if row[:3] != [r["source_contig"], r["source_start"], r["source_end"]]:
                    raise ValueError(f"BED mismatch at {row[3]}")
                requests[row[0]].append((r, int(row[1]), int(row[2])))
    if wanted:
        raise ValueError("missing BED members")

    def flush(chrom, seq):
        for r, a, b in requests.pop(chrom, []):
            if not 0 <= a < b <= len(seq):
                raise ValueError("invalid source interval")
            left, right = max(0, a-inset), b+inset
            for side, chunk in (("L", seq[max(0, left-span):left]), ("R", seq[right:right+span])):
                r[side + "_bp"] = len(chunk)
                if chunk:
                    stream.write((">" + r["query"] + side + "\n").encode() + chunk + b"\n")

    chrom, seq = None, bytearray()
    with info["fasta"].open("rb") as f:
        for line in f:
            if line.startswith(b">"):
                flush(chrom, seq)
                chrom, seq = line[1:].split()[0].decode(), bytearray()
            elif chrom in requests:
                seq.extend(line.strip())
    flush(chrom, seq)
    if requests:
        raise ValueError("missing source contigs")


def prepare(args):
    data = locate(args.prod, args.states)
    manifest = {r["genome_id"]: dict(fasta=(args.manifest.parent / r["fasta"]).resolve(),
                                     bed=args.manifest.parent / r["te_annotation"])
                for r in rows(args.manifest)}
    out = args.output
    out.mkdir(parents=True)
    with (out / "flanks.fa").open("wb") as f:
        for g in sorted({r["source"] for r in data}):
            extract(manifest[g], [r for r in data if r["source"] == g], f)
    write(out / "cohort.tsv", data)
    print("Extracted", len(data), "source pairs", flush=True)
    cmd = [args.minimap2, *FLAGS, "-t", "2", str(manifest[TARGET]["fasta"]), str(out / "flanks.fa")]
    with (out / "direct.paf").open("wb") as paf, (out / "minimap2.log").open("wb") as log:
        subprocess.run(cmd, stdout=paf, stderr=log, check=True)


def placement(r, side, alignments):
    """Map the source TE-facing interbase boundary along a single primary."""
    primary = [p for p in alignments if "tp:A:P" in p[12:]]
    out = dict(primaries=len(primary), status="MISSING", reason="NO_PRIMARY",
               mapq=".", paired=".", clip=".", contig=".", strand=".", pos=".", error=".")
    if len(primary) != 1:
        if primary:
            out["reason"] = "MULTIPLE_PRIMARY"
        return out
    p = primary[0]
    qlen, a, b = map(int, p[1:4])
    if qlen != int(r[side + "_bp"]) or p[4] not in ("+", "-"):
        raise ValueError(f"unexpected alignment for {p[0]}")
    cigar, = [v[5:] for v in p[12:] if v.startswith("cg:Z:")]
    if not re.fullmatch(r"(?:[1-9][0-9]*[=XID])+", cigar):
        raise ValueError(f"expected EQX path for {p[0]}")
    pairs = sum(int(n) for n in re.findall(r"([0-9]+)[=X]", cigar))
    mapq = int(p[11])
    clip = qlen-b if side == "L" else a
    # A left hit uses its query end. At a minus-strand hit that end
    # projects to the lower target coordinate and extends toward smaller t.
    low = (side == "L") == (p[4] == "-")
    pos = int(p[7])-clip if low else int(p[8])+clip
    out.update(mapq=mapq, paired=pairs, clip=clip, contig=p[5], strand=p[4], pos=pos)
    if not 20 <= mapq < 255:
        out["reason"] = "LOW_MAPQ"
    elif pairs < 80:
        out["reason"] = "SHORT_ALIGNMENT"
    elif clip > 40:
        out["reason"] = "CLIPPED_END"
    elif p[5] != r["contig"]:
        out.update(status="CONFLICT", reason="CONTIG")
    elif p[4] != r["strand"]:
        out.update(status="CONFLICT", reason="STRAND")
    else:
        # A target hit that uses its lower boundary ends at the larger
        # projected TE endpoint, and conversely for its upper boundary.
        error = abs(pos-int(r["end" if low else "start"]))
        out["error"] = error
        if error <= 100:
            out.update(status="MATCH", reason="WITHIN_100")
        else:
            out.update(status="CONFLICT", reason="DISTANCE")
    return out


def evaluate(out, matrix, scorer=placement):
    selected = list(rows(out / "cohort.tsv"))
    wanted = {r["locus_id"] for r in selected}
    informative = {}
    with matrix.open() as f:
        samples = f.readline().strip().split("\t")[1:]
        if TARGET not in samples:
            raise ValueError("missing target from matrix")
        for line in f:
            lid, *values = line.rstrip("\n").split("\t")
            if lid not in wanted:
                continue
            if lid in informative or len(values) != len(samples):
                raise ValueError(f"invalid matrix row {lid}")
            informative[lid] = (int(values.count("1") >= 2 and values.count("0") >= 1),
                                values[samples.index(TARGET)], "".join(values))
    if informative.keys() != wanted:
        excluded = matrix.with_name(matrix.name.replace(".matrix.tsv", ".excluded.tsv"))
        for r in rows(excluded):
            if r["locus_id"] in wanted and r["locus_id"] not in informative:
                informative[r["locus_id"]] = (0, "EXCLUDED", r["reason"])
        if informative.keys() != wanted:
            raise ValueError("unaccounted missing matrix rows")
    hits = defaultdict(list)
    with (out / "direct.paf").open() as f:
        for row in csv.reader(f, delimiter="\t"):
            hits[row[0]].append(row)
    sums = {subset+"_"+kind: Counter(total=0, MATCH=0, CONFLICT=0, MISSING=0,
                                        one=0, neither=0, one_conflict=0)
            for subset in ("all", "informative") for kind in ("both", *KINDS.values())}
    for r in selected:
        flag, target, pattern = informative[r["locus_id"]]
        r.update(informative=flag, matrix_target=target, pattern=pattern)
        status = []
        for side in ("L", "R"):
            call = scorer(r, side, hits.pop(r["query"]+side, []))
            status.append(call["status"])
            r.update({side+"_"+k: v for k, v in call.items()})
        result = "MISSING" if "MISSING" in status else "CONFLICT" if "CONFLICT" in status else "MATCH"
        r["result"] = result
        for subset in (["all", "informative"] if flag else ["all"]):
            for kind in ("both", KINDS[r["state"]]):
                count = sums[subset+"_"+kind]
                count["total"] += 1
                count[result] += 1
                if result == "MISSING":
                    count["neither" if status.count("MISSING") == 2 else "one"] += 1
                    if "CONFLICT" in status:
                        count["one_conflict"] += 1
    if hits:
        raise ValueError("unexpected queries in PAF")
    write(out / "audit.tsv", selected)
    subset = [r for r in selected if r["informative"]]
    if subset:
        write(out / "informative.tsv", subset)
    summary = dict(flags=FLAGS, target=TARGET, matrix_order=samples, counts=sums,
                   exact_source_counts=Counter(r["exact_sources"] for r in selected),
                   source_counts=Counter(r["source"] for r in selected),
                   matrix_target=Counter(r["matrix_target"] for r in selected),
                   flank_reasons=Counter(r[s+"_reason"] for r in selected for s in ("L", "R")))
    text = json.dumps(summary, indent=2, sort_keys=True)
    (out / "summary.json").write_text(text+"\n")
    print(text)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--states", type=Path, required=True)
    p.add_argument("--prod", type=Path, required=True)
    p.add_argument("--matrix", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--minimap2", default="minimap2")
    args = p.parse_args()
    prepare(args)
    evaluate(args.output, args.matrix)


if __name__ == "__main__":
    main()

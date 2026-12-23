#!/usr/bin/env python3
"""Separate post hoc neighborhood test, excluding the inner 500 bp on both sides."""
import argparse
from pathlib import Path
import re
import subprocess

from audit_outgroup import rows, write, extract, TARGET, FLAGS, evaluate

INSET, SPAN = 500, 4500


def align(args):
    cohort = list(rows(args.cohort))
    if len(cohort) != 728 or {r["genome_id"] for r in cohort} != {TARGET}:
        raise ValueError("expected the original droAna2 audit cohort")
    genomes = {r["genome_id"]: dict(fasta=(args.manifest.parent / r["fasta"]).resolve(),
                                    bed=args.manifest.parent / r["te_annotation"])
               for r in rows(args.manifest)}
    out = args.output
    out.mkdir(parents=True)
    with (out / "flanks.fa").open("wb") as f:
        for g in sorted({r["source"] for r in cohort}):
            extract(genomes[g], [r for r in cohort if r["source"] == g], f, SPAN, INSET)
    write(out / "cohort.tsv", cohort)
    cmd = [args.minimap2, *FLAGS, "-t", "2", str(genomes[TARGET]["fasta"]), str(out / "flanks.fa")]
    with (out / "direct.paf").open("wb") as paf, (out / "minimap2.log").open("wb") as log:
        subprocess.run(cmd, stdout=paf, stderr=log, check=True)


def neighborhood(r, side, alignments):
    """Choose a unique longest qualified primary before reading prediction geometry."""
    primary = [p for p in alignments if "tp:A:P" in p[12:]]
    result = dict(primaries=len(primary), status="MISSING", reason="NO_PRIMARY",
                  mapq=".", paired=".", clip=".", contig=".", strand=".", start=".", end=".",
                  pos=".", error=".", expected_side=".")
    qualified = []
    for p in primary:
        if int(p[1]) != int(r[side+"_bp"]) or p[4] not in ("+", "-"):
            raise ValueError(f"invalid alignment {p[0]}")
        if not 20 <= int(p[11]) < 255:
            continue
        cg, = [v[5:] for v in p[12:] if v.startswith("cg:Z:")]
        if not re.fullmatch(r"(?:[1-9][0-9]*[=XID])+", cg):
            raise ValueError(f"expected EQX path for {p[0]}")
        paired = sum(int(n) for n in re.findall(r"([0-9]+)[=X]", cg))
        if paired >= 200:
            qualified.append((paired, p))
    if not qualified:
        if primary:
            result["reason"] = "NO_QUALIFIED_PRIMARY"
        return result
    qualified.sort(key=lambda item: -item[0])
    pairs, p = qualified[0]
    if len(qualified) > 1 and qualified[1][0] == pairs:
        result["reason"] = "TIED_PRIMARY"
        return result
    clip = int(p[1])-int(p[3]) if side == "L" else int(p[2])
    lo, hi = int(p[7]), int(p[8])
    left = (side == "L") == (p[4] == "+")
    pos = hi+INSET+clip if left else lo-INSET-clip
    result.update(mapq=int(p[11]), paired=pairs, clip=clip, contig=p[5], strand=p[4],
                  start=lo, end=hi, pos=pos)
    if p[5] != r["contig"]:
        result.update(status="CONFLICT", reason="CONTIG")
    elif p[4] != r["strand"]:
        result.update(status="CONFLICT", reason="STRAND")
    else:
        # On a reverse projection L must be beyond the upper target boundary
        # and R below the lower one. Both tests imply correctly ordered blocks.
        outside = hi <= int(r["start"]) if left else lo >= int(r["end"])
        error = abs(pos-int(r["start" if left else "end"]))
        result.update(expected_side=int(outside), error=error)
        if not outside:
            result.update(status="CONFLICT", reason="NOT_FLANKING")
        elif error > 2000:
            result.update(status="CONFLICT", reason="DISTANCE")
        else:
            result.update(status="MATCH", reason="WITHIN_2000")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--cohort", type=Path, required=True)
    p.add_argument("--matrix", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--minimap2", default="minimap2")
    args = p.parse_args()
    align(args)
    evaluate(args.output, args.matrix, neighborhood)


if __name__ == "__main__":
    main()

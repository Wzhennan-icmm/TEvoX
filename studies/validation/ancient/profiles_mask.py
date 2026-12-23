"""Cross-check the untyped indel panels against all Dfam models, including exclusions."""
import argparse
import hashlib
from pathlib import Path
import subprocess

from profiles import MANIFEST, RELAX, columns, models, read, write


def longest_first(path, destination):
    # nhmmer 3.3.2 cannot determine the target alphabet from a 10 bp first record.
    lines = path.read_text().splitlines()
    if len(lines) % 2 or not all(h.startswith(">") for h in lines[::2]):
        raise ValueError("Expected the unwrapped indel FASTA")
    with destination.open("w") as out:
        for h, seq in sorted(zip(lines[::2], lines[1::2]), key=lambda r: -len(r[1])):
            out.write(f"{h}\n{seq}\n")
    return destination


def evaluate(work, out, path, arm, model_map):
    names = [line[1:] for line in path.read_text().splitlines() if line.startswith(">")]
    loci = {name.split(".")[0] for name in names}
    if not loci or len(names) != len(set(names)):
        raise ValueError("Bad indel FASTA")
    masked = set()
    hits = []
    for f in columns(work / (arm + ".tbl")):
        target, _, name, acc, _, _, start, end, _, _, size, strand, e, bits = f[:14]
        if target not in names or model_map[acc]["name"] != name or float(e) > .01:
            raise ValueError("Inconsistent indel screen")
        locus = target.split(".")[0]
        hits.append(dict(locus=locus, target=target, accession=acc, name=name,
                         start=start, end=end, length=size, strand=strand, e=e, bits=bits))
        masked.add(locus)
    write(out / (arm + "-hits.tsv"),
          "locus target accession name start end length strand e bits", hits)
    return dict(panel=arm, targets=len(names), loci=len(loci), hits=len(hits),
                masked_loci=len(masked), sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("indels", "short", "work", "output"):
        p.add_argument("--" + option, type=Path, required=True)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    records = read(MANIFEST)
    db = models(args.work, records, args.download)
    index = {r["accession"]: r for r in records}
    summary = []
    for arm, path in [("indels", args.indels), ("short", args.short)]:
        db_targets = longest_first(path, args.work / "short.fa") if arm == "short" else path
        subprocess.run(["nhmmer", "--cpu", "0", "-Z", "1", "-E", "0.01", *RELAX,
                        "--noali", "-o", args.work / (arm + ".out"), "--tblout",
                        args.work / (arm + ".tbl"), db, db_targets], check=True)
        summary.append(evaluate(args.work, args.output, path, arm, index))
    write(args.output / "mask.tsv", "panel targets loci hits masked_loci sha256", summary)


if __name__ == "__main__":
    main()

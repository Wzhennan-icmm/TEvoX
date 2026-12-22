#!/usr/bin/env python3
"""Build six Drosophila FASTA/BED pairs from checksum-pinned UCSC files."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile

BASE = "https://hgdownload.soe.ucsc.edu/goldenPath"
MIN_BP = 10_000
TE_CLASSES = {"DNA", "LINE", "LTR", "RC", "SINE", "Retroposon"}
# UCSC assembly, scientific name, release, compressed FASTA and RepeatMasker SHA-256.
ASSEMBLIES = {
    "dm6": ("Drosophila melanogaster", "Aug 2014 BDGP Release 6 + ISO1 MT",
            "2fcace3b24c50300d8ced6ad8fb465ac51cb4820cc20ad6ff801aabd7046aa82",
            "40616a52925ff34cd8187d4ba0cfba3edf933111ee4c1f61faad563d10b109fd"),
    "droSim1": ("Drosophila simulans", "Apr 2005 WUGSC mosaic 1.0",
                "b649f62a05c3027165cc9f9fbe27749a758c9ccf524655457022c3485e2d0aa0",
                "c3327b03e40b4e91ffc079b1559af37c680eff672a6985af21fb2800008a037e"),
    "droSec1": ("Drosophila sechellia", "Oct 2005 Broad",
                "32bb875737252074a9012e0a5085f221d61134b2625512890c45d0c5ab57af84",
                "7b8ba7321e1a658ce3c5a8a85690d986513846de40d70a446f0e77205b2b0fb0"),
    "droYak2": ("Drosophila yakuba", "Nov 2005 WUGSC 7.1",
                "0cedae08704279246b5d8d6113c8944d2b3be663d4847337dde0c73b0f5962c6",
                "5c969ea7e35b7ac474b8764222da5a87977f9812109c630afae7df8f6493c91b"),
    "droEre1": ("Drosophila erecta", "Aug 2005 Agencourt prelim",
                "402a90cef6a030d6b40c5cfac4e1fdd5d507afac571af4ab7702c628cdf74cca",
                "584615c35eb6c72ce083c86db75fac895895a3df08f9a124b73dcd60959e9248"),
    "droAna2": ("Drosophila ananassae", "Aug 2005 Agencourt prelim",
                "57f8a55e1dc014a511a0637b4a8aecfff958f20676e9d30c80e7cbc3820288f6",
                "c3ebf312af462fc48c59a8053f7bd26c631d7fc55dd0a0c860d9eccbe527814f"),
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(path, url, expected, offline):
    source = path
    if not path.exists() and not offline:
        source = path.with_suffix(".part")
        subprocess.run(["curl", "-fsSL", "--retry", "2", "--max-time", "600",
                        "-o", str(source), url], check=True)
    if digest(source) != expected:
        raise ValueError(f"SHA-256 mismatch for {source} from {url}")
    if source != path:
        source.replace(path)
    return {"url": url, "sha256": expected, "bytes": path.stat().st_size}


def fasta(source, dest):
    lengths = {}
    kept = set()
    with gzip.open(source, "rb") as handle, dest.open("wb") as out:
        for record in handle.read().split(b">")[1:]:
            header, sequence = record.split(b"\n", 1)
            name = header.split()[0].decode("ascii")
            if name in lengths:
                raise ValueError(f"duplicate sequence {name} in {source}")
            lengths[name] = len(sequence.replace(b"\n", b""))
            if name != "chrM" and lengths[name] >= MIN_BP:
                kept.add(name)
                out.write(b">" + record)
    return lengths, kept


def annotations(path):
    if path.name.endswith(".tar.gz"):
        with tarfile.open(path, "r:gz") as archive:
            for member in archive:
                if not member.isfile() or not member.name.endswith(".fa.out"):
                    raise ValueError(f"unexpected RepeatMasker member {member.name}")
                with archive.extractfile(member) as handle:
                    for line in handle:
                        fields = line.decode("ascii").split()
                        if not fields or fields[0] in {"SW", "score"}:
                            continue
                        # Native .out uses 1-based closed intervals and C for minus.
                        yield (fields[4], int(fields[5]) - 1, int(fields[6]),
                               "-" if fields[8] == "C" else fields[8],
                               fields[9], fields[10].split("/")[0])
    else:
        with gzip.open(path, "rt", encoding="ascii") as handle:
            for line in handle:
                # UCSC rmsk database coordinates are already BED coordinates.
                fields = line.rstrip("\n").split("\t")
                yield (fields[5], int(fields[6]), int(fields[7]),
                       fields[9], fields[10], fields[11])


def prepare(root, db, offline):
    species, release, fa_hash, rm_hash = ASSEMBLIES[db]
    fa = root / "raw" / f"{db}.fa.gz"
    archive = db in {"droSim1", "droYak2"}
    rm = root / "raw" / (db + (".chromOut.tar.gz" if archive else ".rmsk.txt.gz"))
    rm_url = "bigZips/chromOut.tar.gz" if archive else "database/rmsk.txt.gz"
    sources = [fetch(fa, f"{BASE}/{db}/bigZips/{fa.name}", fa_hash, offline),
               fetch(rm, f"{BASE}/{db}/{rm_url}", rm_hash, offline)]
    seq = root / f"{db}.fa"
    bed = root / f"{db}.bed"
    lengths, kept = fasta(fa, seq)
    counts = Counter()
    selected = []
    for idx, (chrom, start, end, strand, family, cls) in enumerate(annotations(rm), 1):
        if not 0 <= start < end <= lengths[chrom] or strand not in {"+", "-"}:
            raise ValueError(f"invalid annotation {rm} row {idx}")
        counts["raw"] += 1
        if cls not in TE_CLASSES:
            counts["excluded_class"] += 1
        elif chrom not in kept:
            counts["excluded_sequence"] += 1
        else:
            selected.append((chrom, start, end, f"{db}_{idx:06d}", 0, strand, family, cls))
    if not selected:
        raise ValueError(f"no selected annotations for {db}")
    with bed.open("w", encoding="ascii", newline="\n") as out:
        for row in sorted(selected):
            print(*row, sep="\t", file=out)
    bp = sum(lengths[name] for name in kept)
    print(db, len(kept), bp, len(selected), flush=True)
    return dict(species=species, release=release, sources=sources,
                input_sequences=len(lengths), input_bp=sum(lengths.values()),
                sequences=len(kept), bp=bp, fasta_sha256=digest(seq),
                bed_sha256=digest(bed), annotations=counts, te_fragments=len(selected),
                distinct_intervals=len({row[:3] for row in selected}),
                classes=Counter(row[7] for row in selected))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--offline", action="store_true", help="only use existing raw files")
    args = parser.parse_args()
    root = args.output
    (root / "raw").mkdir(parents=True, exist_ok=True)
    metadata = {db: prepare(root, db, args.offline) for db in ASSEMBLIES}
    with (root / "genomes.tsv").open("w", encoding="ascii", newline="\n") as out:
        out.write("genome_id\tfasta\tte_annotation\tmax_locus_copies\n")
        for db in ASSEMBLIES:
            out.write(f"{db}\t{db}.fa\t{db}.bed\t1\n")
    (root / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()

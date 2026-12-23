#!/usr/bin/env python3
"""Recover consensus coordinates for the checksum-pinned six-fly BED collection."""
import argparse
import csv
import gzip
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "real_tree"))
from fly_inputs import ASSEMBLIES, digest


def records(path, native):
    if native:
        with tarfile.open(path, "r:gz") as archive:
            for member in archive:
                if not member.isfile() or not member.name.endswith(".fa.out"):
                    raise ValueError(f"unexpected archive entry {member.name}")
                with archive.extractfile(member) as f:
                    for raw in f:
                        r = raw.decode("ascii").split()
                        if not r or r[0] in ("SW", "score"):
                            continue
                        strand = "-" if r[8] == "C" else r[8]
                        yield ((r[4], int(r[5])-1, int(r[6]), strand, r[9], r[10].split("/")[0]),
                               r[14], r[11:14])
    else:
        with gzip.open(path, "rt", encoding="ascii") as f:
            for line in f:
                r = line.rstrip("\n").split("\t")
                yield ((r[5], int(r[6]), int(r[7]), r[9], r[10], r[11]), r[16], r[13:16])


def convert(root, output):
    with output.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("genome_id", "member_id", "insertion_id", "consensus_start",
                         "consensus_end", "consensus_length", "id_status"))
        for genome, info in ASSEMBLIES.items():
            native = genome in {"droSim1", "droYak2"}
            source = root / "raw" / (genome + (".chromOut.tar.gz" if native else ".rmsk.txt.gz"))
            if digest(source) != info[3]:
                raise ValueError(f"{source}: checksum mismatch")
            bed = {}
            with (root / f"{genome}.bed").open() as f:
                for row in csv.reader(f, delimiter="\t"):
                    if row[3] in bed:
                        raise ValueError(f"duplicate {row[3]}")
                    bed[row[3]] = (row[0], int(row[1]), int(row[2]), row[5], row[6], row[7])
            count = len(bed)
            invalid = 0
            ids = set()
            for idx, (annotation, insertion, positions) in enumerate(records(source, native), 1):
                member = f"{genome}_{idx:06d}"
                if member not in bed:
                    continue
                if bed.pop(member) != annotation:
                    raise ValueError(f"row mismatch for {member}")
                # Both formats use 1-based, closed coordinates on the consensus.
                # On the minus strand they store (remaining), end, begin.
                left, end, right = positions
                begin, remaining = (left, right) if annotation[3] == "+" else (right, left)
                start = int(begin) - 1
                end = int(end)
                length = end + abs(int(remaining.strip("()")))
                ids.add(insertion)
                if not 0 <= start < end <= length:
                    invalid += 1
                    writer.writerow((genome, member, ".", ".", ".", ".", "missing"))
                else:
                    writer.writerow((genome, member, insertion, start, end, length,
                                     "full" if native else "truncated"))
            if bed:
                raise ValueError(f"{genome}: {len(bed)} unmatched BED rows")
            if not native and not ids <= set("123456789"):
                raise ValueError(f"unexpected UCSC ID encoding in {source}")
            print(genome, count, "IDs", len(ids), "invalid", invalid, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="fly_inputs.py output, including raw/")
    parser.add_argument("output", type=Path, help="new metadata TSV")
    options = parser.parse_args()
    convert(options.root, options.output)

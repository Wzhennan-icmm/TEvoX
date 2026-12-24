"""Verify the fixed homologous intron coordinates against RefSeq mRNA summary attributes."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import md5
from io import BytesIO
from pathlib import Path
import re
import subprocess
import sys

from splice16 import evidence, read, write

HERE = Path(__file__).resolve().parent
FIELDS = ("locus_id species protein transcript contig strand start end "
          "all_introns_samples coverage_pct")


def fetch(assembly, md5sum, raw):
    filename = assembly+"_genomic.gff.gz"
    path = raw/filename
    if path.exists():
        blob = path.read_bytes()
    else:
        if not re.fullmatch(r"GCF_[0-9]{9}\.\d+_[A-Za-z0-9_.-]+", assembly):
            raise ValueError(assembly)
        url = "/".join(("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF", assembly[4:7],
                        assembly[7:10], assembly[10:13], assembly, filename))
        blob = subprocess.check_output(["curl", "-fLsS", "--retry", "1", "--max-time", "60", url])
    if md5(blob).hexdigest() != md5sum:
        raise ValueError(filename+" differs from NCBI MD5")
    return BytesIO(blob)


def derive(stream, loci):
    # Only parse records on nominated scaffolds. Require both CDS and exon boundaries.
    wanted = defaultdict(list)
    for r in loci:
        for protein in r["proteins"].split(","):
            wanted[r["contig"], r["strand"], protein].append(r)
    chroms = {c for c, _, _ in wanted}
    exons, cds, notes = defaultdict(list), defaultdict(list), {}
    for line in stream:
        if line.startswith("#"):
            continue
        col = line.rstrip().split("\t")
        c, s = col[0], col[6]
        if col[2] not in {"mRNA", "CDS", "exon"} or c not in chroms:
            continue
        tags = dict(a.split("=", 1) for a in col[8].split(";") if "=" in a)
        if col[2] == "mRNA":
            notes[c, s, tags["ID"]] = evidence(tags.get("model_evidence", ""))
            continue
        for tx in tags.get("Parent", "").split(","):
            coords = (int(col[3])-1, int(col[4]))
            if col[2] == "exon":
                exons[c, s, tx].append(coords)
            elif (c, s, tags.get("protein_id")) in wanted:
                cds[c, s, tx, tags["protein_id"]].append(coords)

    def gaps(pieces):
        ordered = sorted(set(pieces))
        return {(a, b) for (_, a), (b, _) in zip(ordered, ordered[1:]) if a < b}

    for (c, s, tx, protein), pieces in cds.items():
        if (c, s, tx) not in notes:
            continue
        shared = gaps(pieces) & gaps(exons[c, s, tx])
        for r in wanted[c, s, protein]:
            pair = (int(r["start"]), int(r["end"]))
            if pair in shared:
                yield (r["locus_id"], r["species"], protein, tx, c, s, *pair, *notes[c, s, tx])


def prepare(raw, protein_dir, out):
    """Use local GFFs when available. Verify any fetched files in memory."""
    sums = {line.split()[1]: line.split()[0] for line in (HERE/"splice-models.md5").read_text().splitlines()}
    positions = read(protein_dir/"positions.tsv")
    out.mkdir(exist_ok=True, parents=True)

    def process(entry):
        species, assembly = entry["species"], entry["assembly"]
        loci = [r for r in positions if r["species"] == species and r["state"] == "INTRON"]
        if not loci:
            return []
        data = fetch(assembly, sums[assembly+"_genomic.gff.gz"], raw)
        with gzip.open(data, "rt") as src:
            rows = list(derive(src, loci))
        print(species, len(loci), len(rows), flush=True)
        return rows

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = [r for group in pool.map(process, read(HERE/"models.tsv")) for r in group]
    write(out/"transcripts.tsv", FIELDS, sorted(rows))


def score(data, protein_dir, out):
    out.mkdir(exist_ok=True, parents=True)
    obs = defaultdict(list)
    for r in read(data/"transcripts.tsv"):
        obs[r["locus_id"], r["species"]].append(r)
    result = []
    for p in read(protein_dir/"positions.tsv"):
        if p["state"] != "INTRON":
            continue
        key = (p["locus_id"], p["species"])
        rows = obs.pop(key, [])
        for r in rows:
            if any(r[k] != p[k] for k in ("contig", "strand", "start", "end")) or r["protein"] not in p["proteins"].split(","):
                raise ValueError(f"protein mismatch {key}")
        n = max((int(r["all_introns_samples"]) for r in rows if r["all_introns_samples"] != "."), default=".")
        status = "NO_MODEL" if not rows else ("MODEL_ONLY" if n == "." or n == 0 else "RNA_SUMMARY")
        result.append((*key, status, n, len(rows)))
    if obs:
        raise ValueError("unmatched transcript evidence")
    write(out/"rna.tsv", "locus_id species status max_samples transcripts", result)


if __name__ == "__main__":
    {"prepare": prepare, "score": score}[sys.argv[1]](*map(Path, sys.argv[2:]))

"""Audit coding exon joins against annotated coding introns and RNA summaries."""
from collections import Counter, defaultdict, namedtuple
import csv
import gzip
from itertools import product
from pathlib import Path
import re
import sys
from urllib.parse import unquote

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"scripts"))
from tevox_locate import fasta_records  # noqa: E402

CARRIERS = {"yakGCF": "GCF_016746365.2_Prin_Dyak_Tai18E2_2.1",
            "ereGCF": "GCF_003286155.1_DereRS2"}
GCA = {"yakGCA": "GCA_047112585.1_ASM4711258v1", "ereGCA": "GCA_047116545.1_ASM4711654v1"}
TARGETS = tuple(CARRIERS)
JOINS = ("dm6", "droSec1", "droSim1")
STANDARD = dict(zip(map("".join, product("TCAG", repeat=3)),
                    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
MODEL = ("locus_id genome contig start end strand gene transcript phase "
         "offset orientation all_introns_samples coverage_pct")
PANEL = ("locus_id genome role group contig start end strand probe prior offset phase gap motif "
         "spliced_stops retained_stops unspliced_frameshift yak_left yak_right ere_left ere_right "
         "retained_yak_right retained_ere_right dm6_CDS")
Placement = namedtuple("Placement", PANEL.split()[:13])
FAMILY = "locus_id decision offset phase yak_samples ere_samples joined outer_splice outer_join"


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, header, rows):
    columns = header.split()
    with path.open("w") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise ValueError((row, columns))
            out.writerow(row)


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def flip(strand):
    return {"+": "-", "-": "+"}[strand]


def peptide(seq):
    if len(seq) % 3 or set(seq) - set("ACGT"):
        raise ValueError("untranslatable sequence")
    return "".join(STANDARD[seq[i:i+3]] for i in range(0, len(seq), 3))


def evidence(note):
    """RefSeq model_evidence is transcript level. Do not add isoforms or infer missing counts."""
    s = unquote(note)
    n = re.search(r"(\d+) samples? with support for all annotated introns\b", s)
    cov = re.search(r"(\d+(?:\.\d+)?)% coverage of the annotated genomic feature by RNAseq", s)
    return (n[1] if n else ".", cov[1] if cov else ".")


def parse(path, txs):
    """Extract only CDS and mRNA records matching the nominated RefSeq exon pairs."""
    coding, notes = defaultdict(list), {}
    with gzip.open(path, "rt") as stream:
        for row in stream:
            if row.startswith("#"):
                continue
            line = row.rstrip().split("\t")
            if line[2] not in ("CDS", "mRNA"):
                continue
            attr = dict(s.split("=", 1) for s in line[8].split(";") if "=" in s)
            if line[2] == "mRNA":
                if attr.get("ID") in txs:
                    notes[attr["ID"]] = evidence(attr.get("model_evidence", ""))
            elif line[7] in ("0", "1", "2"):
                for tx in attr.get("Parent", "").split(","):
                    if tx in txs:
                        coding[line[0], tx, line[6]].append((int(line[3])-1, int(line[4]), int(line[7])))
    return coding, notes


def cds_phase(segments, a, b, strand):
    """Intron phase = number of codon bases on donor side. GFF phase is bases to skip."""
    ordered = sorted(segments, reverse=(strand == "-"))
    for (x, y, first), (u, v, second) in zip(ordered, ordered[1:]):
        if ((y, u) if strand == "+" else (v, x)) != (a, b):
            continue
        phase = (y - x - first) % 3
        if phase != -second % 3 or y - x < 36 + phase or v - u < 36 - phase:
            return "."
        return phase
    return "."


def model_rows(old, refs, calls, loci):
    # Retain incomplete cases in the audit as well as supported ones.
    features = read(old/"splice/features.tsv")
    for g, root in CARRIERS.items():
        rows = [r for r in features if r["locus_id"] in loci and r["genome"] == g
                and r["feature"] == "INTRON"]
        coding, notes = parse(refs/(root+"_genomic.gff.gz"), {r["transcript"] for r in rows})
        for r in rows:
            k, c, s, tx = (r[t] for t in ("locus_id", "contig", "strand", "transcript"))
            a, b, x, y = [int(r[t]) for t in ("left", "right", "start", "end")]
            call = calls[k, g]
            if (call["contig"], int(call["start"]), int(call["end"])) != (c, x, y):
                raise ValueError(f"misplaced record {k} in {g}")
            phase = cds_phase(coding[c, tx, s], a, b, s)
            offset = (a-x if call["strand"] == "+" else x-a)
            if (a-x != b-y or abs(offset) > 5 or r["donor"]+r["acceptor"] not in
                    ("GTAG", "GCAG", "ATAC") or call["state"] != "F" or call["mask"] != "."):
                offset = "."
            orient = "+" if call["strand"] == s else "-"
            yield (k, g, c, a, b, s, r["gene"], tx, phase, offset, orient, *notes.get(tx, (".", ".")))


def frame_map(rows):
    """Use the same phase, transcript direction and template offset in *both* carriers."""
    frames = defaultdict(lambda: defaultdict(set))
    for r in rows:
        if "." not in (r["phase"], r["offset"]):
            frames[r["locus_id"]][r["genome"]].add(
                (int(r["offset"]), int(r["phase"]), r["orientation"]))
    out = {}
    for k, by_species in frames.items():
        a, b = [by_species[g] for g in TARGETS]
        if a == b and len(a) == 1:
            out[k] = next(iter(a))
    return out


def dm_frames(path):
    """genePredExt exonFrames count coding bases of the partial codon before this exon."""
    frames = defaultdict(list)
    with gzip.open(path, "rt") as f:
        for row in f:
            v = row.rstrip().split("\t")
            if v[13:15] != ["cmpl", "cmpl"]:
                continue
            starts, ends, phases = (list(map(int, v[j].rstrip(",").split(","))) for j in (9, 10, 15))
            for x, y, phase in zip(starts, ends, phases):
                a, b = max(int(v[6]), x), min(int(v[7]), y)
                if b > a and phase >= 0:
                    frames[v[2], v[3]].append((a, b, phase))
    return frames


def continuous(frames, contig, cut, strand, phase):
    for a, b, p in frames.get((contig, strand), []):
        left, right = (cut-a, b-cut) if strand == "+" else (b-cut, cut-a)
        if left >= 36 + phase and right >= 36 - phase and (left+p) % 3 == phase:
            return True
    return False


def projections(old, frames, calls, templates):
    """Project a fixed shift. Do not optimize peptide matches, frame or splice motif in targets."""
    d = old/"empty/bundle"
    for (k, g), r in {**calls, **templates}.items():
        if k not in frames or r.get("mask", ".") != ".":
            continue
        a, b = int(r["start"]), int(r["end"])
        role = "carrier" if g in TARGETS else ("short" if g in JOINS else "replicate")
        state = r.get("state", "J" if a == b else "F")
        yield k, g, role, ".", r["contig"], a, b, r["strand"], "native", state
    group_file = Path(__file__).resolve().parents[1]/"reconstruction/groups.tsv"
    groups = {r["genome_id"]: r["group_id"] for r in read(group_file)}
    distal = {(r["locus_id"], r["target"]): r for r in read(d/"distal.tsv") if r["result"] == "PAIRED"}
    prior = {(r["locus_id"], r["target"]): r for r in read(d/"calls.tsv")}
    for r in read(d/"proximal.tsv"):
        k, g = r["locus_id"], r["target"]
        if k not in frames or g not in groups or (k, g) not in distal or r["known"] != "1":
            continue
        probe = next(t for t in JOINS if (k, t) in templates)
        if r["source"] != probe:
            continue
        left, right = int(r["left"]), int(r["right"])
        if not (0 <= right-left <= 500):
            continue
        x = distal[k, g]
        a, b = (left, right) if x["strand"] == "+" else (-right, -left)
        p = prior[k, g]
        state = p["state"] if p["rank"] == "SUPPORTED" else "?"
        yield k, g, "outer", groups[g], x["contig"], a, b, x["strand"], probe, state


def measurements(seq, a, b, strand, phase):
    """Translate 24 aa around the cut, then retain the gap and translate through the same DNA."""
    left, right = 36 + phase, 36 - phase
    up, down = (left, right) if strand == "+" else (right, left)
    if a-up < 0 or b+down > len(seq) or a > b:
        return None
    window = seq[a-up:b+down].decode()
    if set(window)-set("ACGT"):
        return None
    if strand == "-":
        window = rc(window)
    intron = window[left:-right]
    motif = intron[:2]+"-"+intron[-2:] if len(intron) >= 4 else "."
    mature = peptide(window[:left]+window[-right:])
    retained = peptide(window[:len(window)//3*3])
    return motif, mature, retained


def transfer(anchor, target):
    """Independent 32 bp DNA probes from 49-80 nt on each side, outside the peptide test."""
    left = anchor[:32]
    right = anchor[-32:]
    shifts = []
    for ref, start in ((left, 8), (right, len(target)-40)):
        scores = sorted(((sum(x == y and x in "ACGT" for x, y in
                              zip(ref, target[start+j:start+j+32])), j) for j in range(-8, 9)),
                        reverse=True)
        if scores[0][0] < 20 or scores[0][0] - scores[1][0] < 4:
            return None
        shifts.append(scores[0][1])
    return tuple(shifts)


def sensitivity(measured, contexts, out):
    """Separate diagnostic tables. No changes to original coordinates or model verdict."""
    controls = []
    moved = []
    for (k, g), window in sorted(contexts.items()):
        row = measured[k, g][0]
        a, b, strand, phase, length = row.start, row.end, row.strand, row.phase, row.gap
        if g in TARGETS:
            for j in range(-5, 6):
                body = window[88+j:88+j+length]
                controls.append((k, g, j, body[:2]+"-"+body[-2:]))
            continue
        shifts = [transfer(contexts[k, ref][8:-8], window) for ref in TARGETS]
        if not shifts[0] or shifts[0] != shifts[1]:
            moved.append((k, g, "UNRESOLVED", ".", ".", ".", ".", ".", ".", "."))
            continue
        dl, dr = shifts[0]
        x, y = (a+dl, b+dr) if strand == "+" else (a-dr, b-dl)
        result = measurements(window.encode(), 88+dl, 88+length+dr, "+", phase)
        if not result:
            moved.append((k, g, "BAD_INTERVAL", x, y, ".", ".", ".", ".", "."))
            continue
        signal, joined, retained = result
        refs = [measured[k, ref][1][1] for ref in TARGETS]
        matches = min(sum(x == y != "*" for x, y in zip(joined, ref)) for ref in refs)
        moved.append((k, g, "SAME" if (dl, dr) == (0, 0) else "SHIFT",
                      x, y, signal, matches, joined.count("*"), retained.count("*"), y-x))
    write(out/"transfer.tsv", "locus_id genome status start end motif min_identity24 "
          "spliced_stops retained_stops gap", moved)
    write(out/"offsets.tsv", "locus_id genome transcript_shift motif", controls)


def per_taxon(old, refs, fly, outer, projections_, frames, out):
    db = defaultdict(lambda: defaultdict(list))
    for k, g, role, group, c, a, b, s, probe, prior in projections_:
        shift, phase, direction = frames[k]
        step = shift if s == "+" else -shift
        strand = s if direction == "+" else flip(s)
        db[g][c].append(Placement(k, g, role, group, c, a+step, b+step, strand, probe, prior,
                                  shift, phase, b-a))
    dm = dm_frames(old/"genomes/dm6.ncbiRefSeq.txt.gz")
    measured, contexts = {}, {}
    for g, contigs in db.items():
        if g in (*TARGETS, *GCA):
            path = refs/({**CARRIERS, **GCA}[g]+".fna.gz")
        else:
            path = next(p for p in (old/"genomes"/(g+".fa.gz"), outer/(g+".fa.gz"), fly/(g+".fa"))
                        if p.exists())
        pending = set(contigs)
        for c, seq in fasta_records(path):
            if c not in pending:
                continue
            pending.remove(c)
            for row in contigs[c]:
                a, b, strand, phase = row.start, row.end, row.strand, row.phase
                scores = measurements(seq, a, b, strand, phase)
                if scores:
                    flag = int(a == b and continuous(dm, c, a, strand, phase)) if g == "dm6" else "."
                    measured[row.locus_id, g] = row, scores, flag
                    if 88 <= a and b+88 <= len(seq):
                        chunk = seq[a-88:b+88].decode()
                        contexts[row.locus_id, g] = chunk if strand == "+" else rc(chunk)
            if not pending:
                break
        if pending:
            raise ValueError(f"missing contigs {g} {pending}")
    sensitivity(measured, contexts, out)
    for (k, g), (row, (motif, mature, retained), flag) in sorted(measured.items()):
        matches, keep = [], []
        for carrier in TARGETS:
            ref = measured[k, carrier][1][1]
            for i in (0, 12):
                matches.append(sum(a == b != "*" for a, b in zip(mature[i:i+12], ref[i:i+12])))
            # The last 12 aa are not comparable in a changed frame.
            keep.append("." if row.gap % 3 else sum(a == b != "*" for a, b in zip(retained[-12:], ref[12:])))
        yield (*row, motif, mature.count("*"), retained.count("*"), int(bool(row.gap % 3)),
               *matches, *keep, flag)


def prepare(old, refs, fly, outer, out):
    out.mkdir(parents=True, exist_ok=True)
    calls = {(r["locus_id"], r["genome_id"]): r for r in read(old/"carriers/return/calls.tsv")}
    # As in alpha.15, exclude the one-short-template P10 control from the main panel.
    templates = {(r["locus_id"], r["genome_id"]): r for r in read(old/"empty/bundle/templates.tsv")
                 if r["locus_id"] != "U000885"}
    loci = sorted({k for k, _ in templates})
    if len(loci) != 270:
        raise ValueError("unexpected candidate universe")
    write(out/"loci.tsv", "locus_id", [(k,) for k in loci])
    write(out/"models.tsv", MODEL, sorted(model_rows(old, refs, calls, loci)))
    frames = frame_map(read(out/"models.tsv"))
    print("Carrier-consistent CDS offsets", frames, flush=True)
    locations = projections(old, frames, calls, templates)
    write(out/"per_taxon.tsv", PANEL, per_taxon(old, refs, fly, outer, locations, frames, out))


MOTIFS = {"GT-AG", "GC-AG", "AT-AC"}


def compatible(r):
    """Stop-free translation close to BOTH annotated carriers on BOTH sides of the cut."""
    if int(r["spliced_stops"]):
        return False
    for gene in ("yak", "ere"):
        left, right = [int(r[gene+"_"+side]) for side in ("left", "right")]
        if min(left, right) < 7 or left + right < 17:
            return False
    return True


def support(row):
    if not compatible(row):
        return "LOW_IDENTITY_OR_STOP"
    if int(row["gap"]) == 0:
        if row["genome"] == "dm6" and row["dm6_CDS"] != "1":
            return "NO_CONTINUOUS_CDS"
        return "JOIN" if row["prior"] == "J" else "POSSIBLE_JOIN"
    if row["motif"] not in MOTIFS:
        return "NO_MOTIF"
    if int(row["gap"]) < 30 or row["prior"] == "J":
        return "GAP_CHECK"
    if row["role"] == "carrier":
        return "ANNOTATED"
    if row["unspliced_frameshift"] == "1" or int(row["retained_stops"]) > 0:
        return "SPLICE_LIKE"
    return "NONDISRUPTIVE"


def joined(values):
    return ",".join(sorted(set(values))) or "."


def classify(k, rows, models, frame):
    """A coding intron is a competing explanation, never by itself a test of TE ancestry."""
    status = "CHECK" if models else "UNASSESSED"
    offset, phase, _ = frame or (".", ".", ".")
    samples = []
    for g in TARGETS:
        hits = [int(r["all_introns_samples"]) for r in models if r["genome"] == g
                and r["all_introns_samples"] != "." and r["phase"] != "." and r["offset"] != "."]
        samples.append(max(hits, default="."))
    by_role = defaultdict(set)
    for r in rows:
        if (r["offset"], r["phase"]) != (str(offset), str(phase)):
            raise ValueError(f"projection outside a common coding model at {k}")
        by_role[r["role"], support(r)].add(r["genome"])
    short = by_role["short", "JOIN"]
    if (frame and by_role["carrier", "ANNOTATED"] == set(TARGETS)
            and len(short) >= 2 and short <= set(JOINS)):
        status = "RNA_CDS" if all(n != "." and n > 0 for n in samples) else "MODEL_CDS"
    return (k, status, offset, phase, *samples, joined(short), joined(by_role["outer", "SPLICE_LIKE"]),
            joined(by_role["outer", "JOIN"]))


def score(data, out):
    out.mkdir(parents=True, exist_ok=True)
    by_model, by_taxon = defaultdict(list), defaultdict(list)
    loci = [r["locus_id"] for r in read(data/"loci.tsv")]
    models = read(data/"models.tsv")
    frames = frame_map(models)
    for r in models:
        by_model[r["locus_id"]].append(r)
    diagnostics = []
    seen = set()
    for r in read(data/"per_taxon.tsv"):
        k, g = r["locus_id"], r["genome"]
        if (k, g) in seen or int(r["gap"]) != int(r["end"])-int(r["start"]):
            raise ValueError(f"duplicate or inconsistent {k} {g}")
        seen.add((k, g))
        by_taxon[k].append(r)
        diagnostics.append((k, g, support(r)))
    if len(set(loci)) != len(loci) or (set(by_model) | set(by_taxon)) - set(loci):
        raise ValueError("locus set mismatch")
    verdict = [classify(k, by_taxon[k], by_model[k], frames.get(k)) for k in loci]
    write(out/"verdict.tsv", FAMILY, verdict)
    write(out/"diagnostics.tsv", "locus_id genome coding_context", diagnostics)
    offsets = defaultdict(dict)
    for r in read(data/"offsets.tsv"):
        key = r["locus_id"], int(r["transcript_shift"])
        if r["genome"] in offsets[key]:
            raise ValueError(f"duplicate control {key}")
        offsets[key][r["genome"]] = r["motif"] in MOTIFS
    if (set(offsets) != {(k, j) for k in frames for j in range(-5, 6)}
            or any(set(g) != set(TARGETS) for g in offsets.values())):
        raise ValueError("incomplete offset controls")
    control = []
    for kind in ("annotated", "shifted"):
        obs = [sum(g.values()) for (_, shift), g in offsets.items() if (shift == 0) == (kind == "annotated")]
        control.append((kind, len(obs), obs.count(1), obs.count(2)))
    write(out/"controls.tsv", "arm pairs exactly_one_motif both_motifs", control)
    print("Coding context", dict(Counter(r[1] for r in verdict)))


if __name__ == "__main__":
    {"prepare": prepare, "score": score}[sys.argv[1]](*map(Path, sys.argv[2:]))

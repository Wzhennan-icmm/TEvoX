"""Prediction-independent truth and inputs for the TEvoX challenge."""
import csv
import hashlib
import itertools
import random


SPLITS = {"development": range(4), "holdout": range(20)}
COPIES = (2, 4, 6)
BOOTSTRAP = 2000
DESIGN = "tevox-challenge-v1"
MIN_REDUCTION = .20
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fd:
        for block in iter(lambda: fd.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        if fields:
            writer.writerow(fields.split())
        writer.writerows(rows)


def transform(start, end, size, reverse):
    if reverse:
        return size - end, size - start
    return start, end


def eqx(query, target):
    assert len(query) == len(target)
    ops = ("=" if a == b else "X" for a, b in zip(query, target))
    return [(sum(1 for _ in group), op) for op, group in itertools.groupby(ops)]


class Challenge:
    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.sequences = {}
        self.order = {"O": [], "P": []}
        self.bed = {"O": [], "P": []}
        self.blocks = []
        self.genes = []
        self.paf = []
        self.members = []
        self.states = []
        self.chromosomes = []

    def bases(self, n):
        return "".join(self.rng.choices("ACGT", k=n))

    def contig(self, genome, sequence, reverse=False):
        name = genome + str(len(self.order[genome]))
        self.sequences[name] = sequence
        self.order[genome].append((name, reverse))
        self.chromosomes.append((genome, name, "chr" + name))
        return name

    def annotate(self, chrom, start, end, family, locus, kind, reverse=False):
        genome = chrom[0]
        key = "t%016x" % self.rng.getrandbits(64)
        start, end = transform(start, end, len(self.sequences[chrom]), reverse)
        self.bed[genome].append((chrom, start, end, key, 0,
                                 "-" if reverse else "+", family, "DNA"))
        self.members.append((genome, key, locus, kind))
        return key

    def alignment(self, query, target, start, end, reverse=False, mapq=50, ops=None):
        # Internal target coordinates follow ancestral orientation. For '-' PAF
        # both spans are reported forward and the CIGAR traverses target forward.
        q, t = self.sequences[query], self.sequences[target]
        if ops is None:
            ops = eqx(q[start:end], t[start:end])
        stop = start + sum(n for n, op in ops if op != "I")
        a, b = transform(start, stop, len(t), reverse)
        cigar = "".join(str(n) + op for n, op in (ops[::-1] if reverse else ops))
        self.paf.append((query, len(q), start, end, "-" if reverse else "+",
                         target, len(t), a, b, sum(n for n, op in ops if op == "="),
                         sum(n for n, _ in ops), mapq, "cg:Z:" + cigar))

    def gene_rows(self, chrom, anchors, reverse):
        for i, pos in enumerate(anchors):
            a, b = transform(pos, pos + 30, len(self.sequences[chrom]), reverse)
            self.genes.append((chrom[0], chrom + "_g" + str(i), chrom, a, b,
                               "-" if reverse else "+", chrom, "hap"))

    def copies(self, copies, partial):
        rng = self.rng
        slots = (["clean", "missing", "overlap", "nested", "tandem",
                  "cross_anchor", "competition", "clean"] if not partial
                 else ["weak_anchor", "missing", "conflict", "tandem"])
        rng.shuffle(slots)
        pos = 700
        events = []
        middle = None
        for kind in slots:
            pos += rng.randint(90, 240)
            width = rng.randint(110, 190)
            events.append((pos, pos + width, kind))
            if kind == "cross_anchor":
                middle = pos + width // 2
            if kind == "tandem":
                start = pos + width + rng.randint(10, 70)
                events.append((start, start + width, kind))
            elif kind == "nested":
                events.append((pos + 18, pos + width - 18, kind))
            elif kind in ("overlap", "competition"):
                offset = rng.randint(20, 44)
                events.append((pos + offset, pos + width + offset, kind))
            pos = events[-1][1] + 350

        seq = self.bases(pos + 570)
        q = self.contig("O", seq)
        markers = [90, middle or 360, len(seq) - 120]
        self.gene_rows(q, markers, False)
        truth = []
        for i, (a, b, kind) in enumerate(events):
            locus = q + "_event" + str(i)
            family = "F" + str(rng.randrange(3)) if kind == "clean" else "R"
            self.annotate(q, a, b, family, locus, kind)
            truth.append((a, b, kind, family, locus))
        weak = rng.randrange(copies)
        for j in range(copies):
            reverse = rng.random() < .5
            divergence = rng.uniform(.006, .065)
            target = "".join(rng.choice("ACGT".replace(x, ""))
                             if rng.random() < divergence else x for x in seq)
            t = self.contig("P", target, reverse)
            self.alignment(q, t, 35, 270, reverse)
            self.alignment(q, t, 440, pos + 90, reverse, rng.randint(30, 60))
            self.alignment(q, t, pos + 240, pos + 490, reverse,
                           8 if partial and j == weak else 50)
            self.gene_rows(t, markers, reverse)
            if not partial or j != weak:
                block = len(self.blocks)
                direction = "minus" if reverse else "plus"
                self.blocks.append(
                    f"## Alignment {block}: score=300 e_value=1e-30 N=3 {q}&{t} {direction}\n"
                    + "".join(f" {block}- {i}:\t{q}_g{i}\t{t}_g{i}\t1e-30\n"
                              for i in range(3)))
            for a, b, kind, family, locus in truth:
                if kind == "missing" and (j == weak or rng.random() < .25):
                    continue
                if kind == "conflict" and j == weak:
                    family = "disagree"
                jitter = 27 if kind == "competition" else 7
                shift = rng.randint(-jitter, jitter)
                self.annotate(t, a + shift, b + shift + rng.randint(-4, 4),
                              family, locus, kind, reverse)

    def controls(self):
        # Single-copy decisions are evaluated separately from locus assignment.
        for kind in ("empty", "annotated", "unannotated", "gap", "low_mapq",
                     "weak_left", "low_identity_body", "opposing_family"):
            a = self.rng.randint(180, 245)
            b = a + self.rng.randint(70, 125)
            seq = self.bases(b + 225)
            q = self.contig("O", seq)
            key = self.annotate(q, a, b, "X", q, kind)
            expected = "PRESENT"
            target, ops = seq, None
            if kind in ("empty", "weak_left", "low_mapq"):
                target = seq[:a] + seq[b:]
                ops = [(a, "="), (b - a, "I"), (len(seq) - b, "=")]
                expected = "EMPTY" if kind == "empty" else "ABSTAIN"
                if kind == "weak_left":
                    target = self.bases(a) + seq[b:]
                    ops = eqx(seq[:a], target[:a]) + ops[1:]
            elif kind == "gap":
                target = seq[:a] + "N" * (b - a) + seq[b:]
                expected = "ABSTAIN"
            elif kind == "low_identity_body":
                target = seq[:a] + self.bases(b - a) + seq[b:]
                expected = "ABSTAIN"
            t = self.contig("P", target)
            if kind == "annotated":
                self.annotate(t, a, b, "X", q, kind)
            elif kind == "opposing_family":
                self.annotate(t, a, b, "Y", t, kind)
                expected = "FAMILY_CONFLICT"
            self.alignment(q, t, 0, len(seq), mapq=10 if kind == "low_mapq" else 55,
                           ops=ops)
            self.states.append(("O", key, "P", kind, expected))

    def dense(self):
        # Deliberately pathological two-way K=64 stress case, kept outside
        # headline scores. Both endpoints have 65 closer family-incompatible
        # annotations that cannot be alternative members of the same locus.
        seq = self.bases(1000)
        q = self.contig("O", seq)
        t = self.contig("P", seq)
        self.alignment(q, t, 0, len(seq))
        offset = self.rng.randint(60, 80)
        for chrom, shift, family in ((q, 0, "L"), (t, offset, "R")):
            self.annotate(chrom, 300 + shift, 500 + shift, "X", "shared", "dense")
            for i in range(65):
                center = 300 + offset - shift
                self.annotate(chrom, center + i // 9 - 4, center + 196 + i % 9,
                              family, chrom + str(i), "dense")

    def save(self, root):
        root.mkdir(parents=True, exist_ok=False)
        for genome in self.order:
            with (root / (genome + ".fa")).open("w") as out:
                for name, reverse in self.order[genome]:
                    seq = self.sequences[name]
                    if reverse:
                        seq = seq.translate(COMPLEMENT)[::-1]
                    out.write(">" + name + "\n")
                    for i in range(0, len(seq), 80):
                        out.write(seq[i:i + 80] + "\n")
            self.rng.shuffle(self.bed[genome])
            write_table(root / (genome + ".bed"), "", self.bed[genome])
        self.rng.shuffle(self.paf)
        write_table(root / "paths.paf", "", self.paf)
        write_table(root / "manifest.tsv", "genome_id fasta te_annotation max_locus_copies",
                    [(g, g + ".fa", g + ".bed", 1) for g in self.order])
        write_table(root / "alignments.tsv", "query_id target_id format path",
                    [("O", "P", "paf", "paths.paf")])
        write_table(root / "map.tsv", "genome_id contig chromosome_id", self.chromosomes)
        write_table(root / "members.tsv", "genome_id te_id ancestral_locus stratum", self.members)
        write_table(root / "states.tsv", "source_genome_id source_te_id target_genome_id stratum expected",
                    self.states)
        if self.blocks:
            (root / "blocks.collinearity").write_text("".join(self.blocks))
            write_table(root / "genes.tsv", "genome_id gene_id contig start end strand subgenome_id haplotype_id",
                        self.genes)
            write_table(root / "synteny.tsv", "source_id format collinearity genes wgd_node",
                        [("sim", "mcscanx", "blocks.collinearity", "genes.tsv", "WGD_SIM")])


def generate(root, split):
    cases = {}
    for batch in SPLITS[split]:
        for copies in COPIES:
            name = f"b{batch:02d}_c{copies}"
            seed = f"{DESIGN}/{split}/{name}"
            simulation = Challenge(seed)
            simulation.copies(copies, False)
            simulation.copies(copies, True)
            simulation.controls()
            simulation.save(root / name)
            cases[name] = {"batch": batch, "copies": copies, "seed": seed}
    seed = f"{DESIGN}/{split}/dense"
    dense = Challenge(seed)
    dense.dense()
    dense.save(root / "dense")
    cases["dense"] = {"seed": seed, "secondary": True}
    return cases

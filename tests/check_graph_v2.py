"""End-to-end graph safety, schema, report invariance and helper tests."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

BIN = Path(sys.argv[1]).resolve()
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests/data"


def run(*args, reject=False):
    result = subprocess.run(list(map(str, args)), text=True, capture_output=True)
    assert bool(result.returncode) == reject, (args, result.stdout, result.stderr)


def rows(prefix, table):
    with Path(f"{prefix}.{table}.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check_dna(d):
    (d / "a.fa").write_text(">ref\n" + "A"*1000 + "\n")
    (d / "b.fa").write_text(">c1\n" + "A"*1000 + "\n>c2\n" + "T"*1000 + "\n")
    (d / "a.bed").write_text("ref\t470\t530\tu\t0\t+\tR\tDNA\n")
    (d / "b.bed").write_text("c1\t470\t530\tv\t0\t+\tR\tDNA\nc2\t470\t530\tw\t0\t-\tR\tDNA\n")
    header = "genome_id\tcontig\tchromosome_id\n"
    mapping = d / "chr.tsv"
    paf = d / "a.paf"
    args = [BIN, "pair", "--genome-a", "A", "--genome-b", "B",
            "--fasta-a", d/"a.fa", "--te-a", d/"a.bed",
            "--fasta-b", d/"b.fa", "--te-b", d/"b.bed", "--paf", paf]
    normal_bed = (d/"a.bed").read_text()
    normal_target = (d/"b.bed").read_text()
    for case in ("ok", "reverse_order", "same_chr", "missing_map", "unknown",
                 "missing_flank", "low_mapq", "tie", "one_path", "reverse_anchor",
                 "weak_body", "weak_anchor", "opposed"):
        for key, bed in [("a", normal_bed), ("b", normal_target)]:
            text = bed.replace("470\t530", "490\t510") if case == "weak_body" else bed
            (d / (key+".bed")).write_text(text)
        records = []
        for target, sign in (("c1", "+"), ("c2", "-")):
            for beg, end in ((70, 210), (300, 700), (790, 930)):
                if beg != 300 and case == "one_path":
                    continue
                if beg == 70 and target == "c1" and case == "missing_flank":
                    continue
                strand = "+" if case == "reverse_anchor" and beg == 70 else sign
                a, b = (beg, end) if strand == "+" else (1000-end, 1000-beg)
                mq = 255 if case == "low_mapq" and beg == 790 and target == "c2" else 60
                n = end - beg
                record = f"ref\t1000\t{beg}\t{end}\t{strand}\t{target}\t1000\t{a}\t{b}\t{n}\t{n}\t{mq}\tcg:Z:{n}=\n"
                if target == "c1" and case == "weak_anchor" and beg == 70:
                    record = record.replace("140=", "140X")
                if case == "weak_body" and target == "c1" and beg == 300:
                    record = record.replace("400=", "190=20X190=").replace("\t400\t400", "\t380\t400")
                records.append(record)
                if target == "c1" and case == "opposed":
                    records.append(record.replace("\t+\t", "\t-\t").replace(
                        f"c1\t1000\t{a}\t{b}", f"c1\t1000\t{1000-b}\t{1000-a}"))
                if case == "tie" and target == "c1" and beg == 70:
                    records.append("ref\t1000\t80\t210\t+\tc1\t1000\t80\t210\t130\t130\t60\tcg:Z:130=\n")
        if case == "reverse_order":
            records.reverse()
        paf.write_text("".join(records))
        chrom = {"same_chr": "one", "unknown": "."}.get(case, "two")
        mapping.write_text(header + f"B\tc1\tone\nB\tc2\t{chrom}\n")
        prefix = d / case
        extra = [] if case == "missing_map" else ["--chromosome-map", mapping]
        run(*args, "--inference", "v2", "--dna-synteny", *extra, "--output", prefix)
        run(sys.executable, ROOT / "tests/validate_schema.py", prefix)
        valid = case in ("ok", "reverse_order")
        edges = rows(prefix, "edges")
        assert sum(e["selected"] == "true" for e in edges) == (2 if valid else 1), (case, edges)
        assert all((e["copy_evidence"] == "DNA_COPY_SLOT") == valid for e in edges)
        assert all(e["independent_reciprocal"] == "false" for e in edges)
        assert not any(r["predicted_relation"] in {"WGD_HOMEOLOG", "ALLELIC"}
                       for r in rows(prefix, "relations"))
        if valid:
            assert rows(prefix, "edges") == rows(d/"ok", "edges")
            assert rows(prefix, "loci") == rows(d/"ok", "loci")
            dec = next(r for r in rows(prefix, "decisions") if r["source_te_id"] == "u")
            assert dec["technical_state"] == "AMBIGUOUS" and dec["claimable"] == "false"
    for bad in ("", header, header + "B\tc3\tr\n", header + "B\tc1\tx\nB\tc1\ty\n"):
        mapping.write_text(bad)
        run(*args, "--inference", "v2", "--dna-synteny", "--chromosome-map",
            mapping, "--output", d / "bad", reject=True)
    for bad in (["--inference", "legacy", "--dna-synteny"], ["--inference", "invalid"],
                ["--chromosome-map", mapping], ["--dna-synteny", "--synteny", mapping]):
        run(*args, *bad, "--output", d/"bad", reject=True)
    assert not (d / "bad.run.json").exists()


def check_ranking(d):
    # Bidirectional distractors win both old report rankings, but the only
    # compatible pair is retained at graph K=1, including when not reported.
    for genome, x, y in (("L", 300, 375), ("R", 375, 300)):
        (d / (genome+".fa")).write_text(">c\n" + "A"*1000 + "\n")
        (d / (genome+".bed")).write_text(
            f"c\t{x}\t{x+200}\t{genome}1\t0\t+\tX\tDNA\n"
            f"c\t{y}\t{y+200}\t{genome}2\t0\t+\t{genome}\tDNA\n")
    (d / "rank.paf").write_text("c\t1000\t0\t1000\t+\tc\t1000\t0\t1000\t1000\t1000\t60\tcg:Z:1000=\n")
    for k in (0, 1, 64):
        prefix = d / f"rank{k}"
        run(BIN, "pair", "--inference", "v2", "--genome-a", "L", "--genome-b", "R",
            "--fasta-a", d/"L.fa", "--fasta-b", d/"R.fa", "--te-a", d/"L.bed",
            "--te-b", d/"R.bed", "--paf", d/"rank.paf", "--max-candidates", k,
            "--max-graph-candidates", 1, "--output", prefix)
        run(sys.executable, ROOT/"tests/validate_schema.py", prefix)
        for table in ("edges", "decisions", "instances", "loci", "states", "solver"):
            assert rows(prefix, table) == rows(d/"rank0", table)
        selected = [r for r in rows(prefix, "edges") if r["selected"] == "true"]
        assert [(r["te_a"], r["te_b"]) for r in selected] == [("L1", "R1")]
    assert any(r["candidate_rank"] == "2" and r["graph_retained"] == "true"
               for r in rows(d / "rank0", "candidates"))


def check_formats(d):
    src = DATA / "v05/global"
    bench = DATA / "v05/benchmark"
    prefix = d / "global"
    # With no explicit switch the default must produce a 1.3.0 bundle.
    run(BIN, "graph", "--manifest", src / "manifest.tsv",
        "--alignments", src / "alignments.tsv", "--flank", "20", "--candidate-window",
        "10", "--max-candidates", "0", "--max-graph-candidates", "0", "--output",
        prefix, "--gzip-output")
    run(sys.executable, ROOT / "tests/validate_schema.py", prefix)
    manifest = d / "runs.tsv"
    manifest.write_text("benchmark_schema_version\trun_id\tdataset_id\tmethod_id\tcondition_id\t"
                        "replicate_id\tgroup_id\tprediction_format\tprefix\n"
                        "1.0.0\tv2\tD_GLOBAL\tTEvoX\texact\t1\tcontrolled\ttevox-1.3\tglobal\n")
    command = [sys.executable, ROOT / "scripts/tevox_benchmark.py", "--datasets",
               bench / "datasets.tsv", "--runs", manifest, "--output", d / "audit"]
    run(*command)
    run(sys.executable, ROOT / "scripts/tevox_export_training.py", "--prefix", prefix,
        "--truth", bench / "truth.candidates.tsv", "--dataset-id", "D_GLOBAL",
        "--run-id", "v2", "--output", d / "export")
    assert "graph_retention_reason" not in (d / "export.training.tsv").read_text().splitlines()[0]
    manifest.write_text(manifest.read_text().replace("tevox-1.3", "tevox-1.2"))
    run(*command, reject=True)


with tempfile.TemporaryDirectory() as temp:
    folder = Path(temp)
    check_dna(folder)
    check_ranking(folder)
    check_formats(folder)

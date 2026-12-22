"""Exercise joint copy matching and graph-only anchor crossing in v2."""
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
BINARY = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ["TEVOX_BIN"]).resolve()


def rows(prefix, table):
    with Path(f"{prefix}.{table}.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(directory, label, inputs, mode="v2", *extra):
    prefix = directory / label
    subprocess.run([
        str(BINARY), "graph", "--manifest", str(inputs / "manifest.tsv"),
        "--alignments", str(inputs / "alignments.tsv"), "--inference", mode,
        "--synteny", str(directory / "sources.tsv"), "--flank", "20",
        "--candidate-window", "10", "--output", str(prefix), *extra,
    ], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable, str(ROOT / "validate_schema.py"), str(prefix)],
                   check=True, stdout=subprocess.DEVNULL)
    return prefix


def synteny(directory, contigs, pairs, positions, reverse=False):
    genes = ["genome_id\tgene_id\tcontig\tstart\tend\tstrand\tsubgenome_id\thaplotype_id\n"]
    for key, contig in contigs.items():
        for i, pos in enumerate(positions):
            genes.append(f"{key[0]}\t{key}_G{i}\t{contig}\t{pos}\t{pos+5}\t+\t{key}\th1\n")
    (directory / "genes.tsv").write_text("".join(genes), encoding="utf-8")
    blocks = []
    for number, (a, b) in enumerate(pairs):
        direction = "minus" if reverse else "plus"
        blocks.append(f"## Alignment {number}: score=300.0 e_value=1e-30 "
                      f"N={len(positions)} {contigs[a]}&{contigs[b]} {direction}\n")
        for i in range(len(positions)):
            j = len(positions) - i - 1 if reverse else i
            blocks.append(f"{number}- {i}:\t{a}_G{i}\t{b}_G{j}\t1e-30\n")
    (directory / "blocks.collinearity").write_text("".join(blocks), encoding="utf-8")
    (directory / "sources.tsv").write_text(
        "source_id\tformat\tcollinearity\tgenes\twgd_node\n"
        "joint\tmcscanx\tblocks.collinearity\tgenes.tsv\tWGD1\n", encoding="utf-8")


def check_matching(directory):
    # A_greedy wins the A-B block, but its known family prevents the
    # compatible A_global-B-C triple that gives the larger joint objective.
    inputs = ROOT / "data" / "v05" / "global"
    pairs = [("A", "B"), ("B", "C")]
    contigs = dict.fromkeys("ABC", "chr1")
    synteny(directory, contigs, pairs, [5, 145, 180])
    legacy = run(directory, "legacy", inputs, "legacy")
    exact = run(directory, "exact", inputs, "v2", "--exact-max-edges", "3")
    heuristic = run(directory, "heuristic", inputs, "v2", "--exact-max-edges", "2")
    synteny(directory, contigs, list(reversed(pairs)), [5, 145, 180])
    shuffled = run(directory, "shuffled", inputs)
    for table in ("edges", "solver", "instances"):
        assert rows(exact, table) == rows(shuffled, table)
    old = rows(legacy, "edges")
    assert any(e["te_a"] == "A_global" and e["matching_selected"] == "false"
               for e in old)
    optimum = None
    for prefix, method, status in ((exact, "JOINT_EXACT", "OPTIMAL"),
                                   (heuristic, "JOINT_HEURISTIC", "HEURISTIC")):
        edges = rows(prefix, "edges")
        assert len(edges) == 3 and all(e["matching_method"] == method for e in edges)
        assert all(e["matching_selected"] == e["selected"] for e in edges)
        assert {e["te_a"] for e in edges if e["selected"] == "true"} == {
            "A_global", "B_bridge"}
        # Enumerate all admissible subsets on this star. The leaf A_greedy
        # cannot share a locus with either A_global or C_global.
        weights = {e["te_a"]: float(e["membership_logit"]) for e in edges}
        optimum = max(weights["A_greedy"], weights["A_global"] + weights["B_bridge"])
        solver, = rows(prefix, "solver")
        assert solver["method"] == method and solver["status"] == status
        assert solver["edge_count"] == "3"
        assert math.isclose(float(solver["objective"]), optimum, abs_tol=2e-8)
        bound = optimum if prefix == exact else sum(weights.values())
        assert math.isclose(float(solver["upper_bound"]), bound, abs_tol=2e-8)
    assert optimum > sum(float(e["membership_logit"]) for e in old if e["selected"] == "true")


def pair_inputs(directory):
    (directory / "manifest.tsv").write_text(
        "genome_id\tfasta\tte_annotation\tmax_locus_copies\n"
        "A\tA.fa\tA.bed\t1\nB\tB.fa\tB.bed\t1\n", encoding="utf-8")
    (directory / "alignments.tsv").write_text(
        "query_id\ttarget_id\tpaf\nA\tB\tA_B.paf\n", encoding="utf-8")


def check_tie(directory):
    # Both assignments give the same total displacement, 20+20 or 0+40.
    # Prefer the one with the stronger weakest link, even if the 0-shift
    # edge ranks first. Check both exact and bounded search.
    pair_inputs(directory)
    synteny(directory, {"A": "A", "B": "B"}, [("A", "B")], [10, 60, 270])
    for genome, pos in (("A", 110), ("B", 90)):
        (directory / f"{genome}.fa").write_text(
            f">{genome}\n{'A' * 300}\n", encoding="utf-8")
        (directory / f"{genome}.bed").write_text("".join(
            f"{genome}\t{pos + i}\t{pos + i + 100}\t{genome}{i}\t0\t+\tF\tDNA\n"
            for i in (0, 20)), encoding="utf-8")
    (directory / "A_B.paf").write_text(
        "A\t300\t0\t300\t+\tB\t300\t0\t300\t300\t300\t60\tcg:Z:300=\n",
        encoding="utf-8")
    for limit in ("4", "0"):
        prefix = run(directory, "tie" + limit, directory, "v2",
                     "--candidate-window", "100", "--exact-max-edges", limit)
        edges = rows(prefix, "edges")
        assert len(edges) == 4
        assert {(e["te_a"], e["te_b"]) for e in edges if e["selected"] == "true"} == {
            ("A0", "B0"), ("A20", "B20")}
        totals = [sum(float(e["membership_logit"]) for e in edges if e["selected"] == state)
                  for state in ("true", "false")]
        assert math.isclose(*totals, abs_tol=2e-8)


def check_crossing(directory):
    # One source with two competing copies. Every TE overlaps the center
    # anchor, so the original assignments remain BLOCK_INTERIOR.
    contigs = {k: k for k in ("A0", "B0", "B1")}
    pairs = [("A0", "B0"), ("A0", "B1")]
    pair_inputs(directory)
    (directory / "A.fa").write_text(f">A0\n{'A' * 300}\n", encoding="utf-8")
    for genome, keys in (("A", ["A0"]), ("B", ["B0", "B1"])):
        (directory / f"{genome}.bed").write_text(
            "".join(f"{key}\t130\t170\t{key}_TE\t0\t+\tF\tDNA\n" for key in keys),
            encoding="utf-8")
    for label, positions, reverse, strand, op, expected in (
        ("paired", [10, 145, 270], False, "+", "=", True),
        ("reverse", [10, 145, 270], True, "-", "=", True),
        ("discordant", [10, 145, 270], True, "+", "=", False),
        ("two_anchors", [10, 135, 155, 270], False, "+", "=", False),
        ("missing_identity", [10, 145, 270], False, "+", "M", False),
    ):
        synteny(directory, contigs, pairs, positions, reverse)
        base = "A" if strand == "+" else "T"
        (directory / "B.fa").write_text(
            "".join(f">{key}\n{base * 300}\n" for _, key in pairs), encoding="utf-8")
        (directory / "A_B.paf").write_text("".join(
            f"A0\t300\t0\t300\t{strand}\t{target}\t300\t0\t300\t300\t300\t60\tcg:Z:300{op}\n"
            for _, target in pairs), encoding="utf-8")
        prefix = run(directory, label, directory)
        assert all(r["assignment"] == "BLOCK_INTERIOR" for r in rows(prefix, "te_contexts"))
        edges = rows(prefix, "edges")
        assert len(edges) == 2
        assert all(r["context_relation"] == "UNKNOWN" for r in edges)
        assert all((r["matching_group_id"] != ".") == expected for r in edges)
        assert all((r["copy_evidence"] == "MCSCANX_CROSSING") == expected for r in edges)
        assert sum(e["selected"] == "true" for e in edges) == (2 if expected else 1)
        source, = [r for r in rows(prefix, "decisions") if r["source_te_id"] == "A0_TE"]
        assert source["technical_state"] == "AMBIGUOUS" and source["claimable"] == "false"
        if label == "paired":
            legacy = run(directory, "no_crossing", directory, "legacy")
            assert sum(e["selected"] == "true" for e in rows(legacy, "edges")) == 1
            # One rescue does not raise the quota on an unsupported copy.
            paf = directory / "A_B.paf"
            paf.write_text(paf.read_text().replace("300=", "300M", 1), encoding="utf-8")
            mixed = rows(run(directory, "mixed", directory), "edges")
            assert len(mixed) == 2
            assert sum(e["copy_evidence"] == "MCSCANX_CROSSING" for e in mixed) == 1
            assert sum(e["selected"] == "true" for e in mixed) == 1


if __name__ == "__main__":
    with TemporaryDirectory() as scratch:
        check_matching(Path(scratch))
        check_crossing(Path(scratch))
        check_tie(Path(scratch))

#!/usr/bin/env python3
"""Run paired, frozen TEvoX simulation challenges. See challenge.md."""
import argparse
import collections
import csv
import hashlib
import json
import random
import subprocess
import sys
from pathlib import Path
from statistics import mean

from challenge_design import (BOOTSTRAP, COPIES, DESIGN, MIN_REDUCTION, SPLITS,
                              digest, generate)
import synthetic_suite

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
import tevox_benchmark as benchmark


LOCKS = {
    "development": "e3b47ea1d7f5d9d56b156769e13950830f86dd2127fb1df92e21f48c87127709",
    "holdout": "0a414dc6f96934f03fd288348d536e5b34b757e604c0352033134b9ec4a3f047",
}
MODES = ("legacy_plain", "legacy_mcscanx", "v2_plain", "v2_mcscanx", "v2_dna")
COMPARISONS = {
    "mcscanx": (("legacy_mcscanx",), ("v2_mcscanx",)),
    "plain": (("legacy_plain",), ("v2_plain",)),
    "dna": (("legacy_plain",), ("v2_dna",)),
    "primary": (("legacy_mcscanx", "legacy_plain"), ("v2_mcscanx", "v2_dna")),
}
FIELDS = ("b_cubed_f1", "b_cubed_precision", "b_cubed_recall", "pairwise_precision",
          "pairwise_recall", "pairwise_f1", "adjusted_rand_index", "truth_member_prediction_coverage",
          "false_merge_pairs", "false_split_pairs", "state_accuracy", "state_coverage",
          "empty_recall", "unsafe_claims", "false_empty_claims")


def save(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def inventory(root):
    return {p.relative_to(root).as_posix(): digest(p) for p in root.glob("*/*")}


def lock_id(files):
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def state_metrics(labels, decisions):
    # No predicted decision is distinct from an explicit, correct abstention.
    fields = ("source_genome_id", "source_te_id", "target_genome_id")
    predictions = {}
    for row in decisions:
        key = tuple(row[field] for field in fields)
        if key in predictions:
            raise ValueError("duplicate decision")
        if row["claimable"] not in {"true", "false"}:
            raise ValueError("invalid claimability")
        if row["claimable"] == "false":
            actual = "ABSTAIN"
        elif row["annotation_state"] == "FAMILY_CONFLICT":
            actual = "FAMILY_CONFLICT"
        else:
            actual = row["biological_state"]
        predictions[key] = actual
    results = {}
    calls = correct = unsafe = false_empty = positives = detected = 0
    for row in labels:
        expected = row["expected"]
        actual = predictions.get(tuple(row[f] for f in fields), "MISSING")
        if row["stratum"] in results:
            raise ValueError("duplicated state control")
        results[row["stratum"]] = [expected, actual]
        called = actual not in ("ABSTAIN", "MISSING")
        if expected != "ABSTAIN":
            calls += called
            positives += 1
            correct += actual == expected
        else:
            unsafe += called
        false_empty += actual == "EMPTY" and expected in {"PRESENT", "FAMILY_CONFLICT"}
        detected += expected == actual == "EMPTY"
    if not results:
        return {}
    empty = sum(x[0] == "EMPTY" for x in results.values())
    if not empty or not positives:
        raise ValueError("state controls must include a known empty")
    return {"state_controls": results, "state_accuracy": correct / positives,
            "state_coverage": calls / positives, "unsafe_claims": unsafe,
            "false_empty_claims": false_empty,
            "empty_recall": detected / empty}


def evaluate(root, prefix, original):
    truth_path = root / ("truth.members.tsv" if original else "members.tsv")
    truth = {}
    strata = collections.defaultdict(list)
    for row in rows(truth_path):
        node = row["genome_id"], row["te_id"]
        if node in truth:
            raise ValueError("duplicate truth member")
        truth[node] = row["ancestral_locus"]
        strata[row.get("stratum", "original")].append(node)
    pred, loci, _ = benchmark.predicted_loci(prefix)
    m = benchmark.clustering_metrics(truth, pred, exhaustive=True)
    m["false_merge_pairs"] = m["predicted_pairs"] - m["true_positive_pairs"]
    m["false_split_pairs"] = m["truth_pairs"] - m["true_positive_pairs"]
    # Compute subgroup contributions against full clusters, so a cross-group
    # merge is penalized on both sides and no missed node escapes the mean.
    sizes = collections.Counter(truth.values())
    counts = collections.Counter((truth[k], v) for k, v in pred.items())
    m["strata"] = {}
    for kind, nodes in strata.items():
        precision = sum(counts[truth[k], pred[k]] / len(loci[pred[k]])
                        for k in nodes if k in pred) / len(nodes)
        recall = sum(counts[truth[k], pred[k]] / sizes[truth[k]]
                     for k in nodes if k in pred) / len(nodes)
        m["strata"][kind] = {"members": len(nodes), "precision": precision, "recall": recall}
    if not original:
        m.update(state_metrics(rows(root / "states.tsv"), rows(Path(str(prefix) + ".decisions.tsv"))))
    return m


def run_case(args, root, mode, prefix, original=False):
    legacy = mode.startswith("legacy")
    baseline = args.baseline if legacy else None
    command = [baseline or args.tevox, "graph", "--manifest", root / "manifest.tsv",
               "--alignments", root / "alignments.tsv", "--output", prefix]
    if not baseline:
        command += ["--inference", "legacy" if legacy else "v2"]
    if mode.endswith("mcscanx"):
        command += ["--synteny", root / "synteny.tsv"]
    elif mode == "v2_dna":
        command += ["--dna-synteny", "--chromosome-map", root / "map.tsv"]
    if original:
        command += ["--flank", "20", "--candidate-window", "10"]
    prefix.parent.mkdir(parents=True, exist_ok=True)
    command = [str(s) for s in command]
    with prefix.with_suffix(".log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    marker = prefix.with_suffix(".run.json")
    meta = json.loads(marker.read_text())
    if meta["schema_version"] != ("1.2.0" if legacy else "1.3.0"):
        raise ValueError(f"unexpected algorithm schema in {marker}")
    return {"command": command, "run_sha256": digest(marker),
            "metrics": evaluate(root, prefix, original)}


def batch_values(reports, split, modes):
    values = []
    for batch in SPLITS[split]:
        scores = [reports[f"b{batch:02d}_c{n}"][mode]["metrics"]
                  for n in COPIES for mode in modes]
        values.append({field: mean(m[field] for m in scores) for field in FIELDS})
    return values


def diagnostics(reports, split):
    result = {}
    for mode in MODES:
        groups = {n: [reports[f"b{i:02d}_c{n}"][mode]["metrics"] for i in SPLITS[split]]
                  for n in COPIES}
        by_copy = {str(n): {field: mean(row[field] for row in group) for field in FIELDS}
                   for n, group in groups.items()}
        scores = [row for group in groups.values() for row in group]
        by_stratum = {
            kind: {field: mean(row["strata"][kind][field] for row in scores)
                   for field in ("precision", "recall")}
            for kind in scores[0]["strata"]}
        states = collections.defaultdict(collections.Counter)
        for row in scores:
            for kind, (expected, actual) in row["state_controls"].items():
                states[kind][expected + "->" + actual] += 1
        result[mode] = {"by_copies": by_copy, "by_stratum": by_stratum, "controls": states}
    return result


def reduction(old, new):
    return (new - old) / (1 - old) if old < 1 else None


def compare(old, new):
    if not old or len(old) != len(new):
        raise ValueError("paired batches required")
    result = {}
    for field in FIELDS:
        left = mean(row[field] for row in old)
        right = mean(row[field] for row in new)
        result[field] = {"legacy": left, "candidate": right, "delta": right - left}
    f = result["b_cubed_f1"]
    f["relative_error_reduction"] = reduction(f["legacy"], f["candidate"])
    rng = random.Random(DESIGN + "/paired")
    deltas, reductions = [], []
    for _ in range(BOOTSTRAP):
        indices = rng.choices(range(len(old)), k=len(old))
        left = sum(old[i]["b_cubed_f1"] for i in indices) / len(old)
        right = sum(new[i]["b_cubed_f1"] for i in indices) / len(new)
        deltas.append(right - left)
        reductions.append(reduction(left, right))
    for key, values in (("delta", deltas), ("relative_error_reduction", reductions)):
        if None in values:
            f[key + "_ci95"] = None
        else:
            values.sort()
            f[key + "_ci95"] = [values[BOOTSTRAP // 40], values[-1 - BOOTSTRAP // 40]]
    return result


def acceptance(comparison):
    changes = comparison["primary"]
    gain = changes["b_cubed_f1"]["relative_error_reduction"]
    checks = {"error_reduction": gain is not None and gain >= MIN_REDUCTION}
    for field in ("pairwise_precision", "truth_member_prediction_coverage",
                  "state_accuracy", "state_coverage", "empty_recall"):
        checks[field] = changes[field]["delta"] >= 0
    for field in ("unsafe_claims", "false_empty_claims"):
        checks[field] = changes[field]["delta"] <= 0
    return checks


def original_suite(args):
    """Use the previous simulator and fixed quotas for all 36 regression pairs."""
    reports = {}
    for n in COPIES:
        for missing in (False, True):
            for seed in (17, 31, 53):
                name = f"c{n}_missing{int(missing)}_s{seed}"
                root = args.output / "original" / name
                synthetic_suite.generate(root, 128, n, seed, missing)
                for prior in ("plain", "mcscanx"):
                    pair = {}
                    for algorithm in ("legacy", "v2"):
                        mode = algorithm + "_" + prior
                        pair[algorithm] = run_case(
                            args, root, mode, args.output / "old-runs" / name / mode, True)
                    fields = ("b_cubed_f1", "pairwise_precision", "truth_member_prediction_coverage")
                    pair["passed"] = all(pair["v2"]["metrics"][k] >= pair["legacy"]["metrics"][k]
                                         for k in fields)
                    reports[name + "_" + prior] = pair
    save(args.output / "original.json", reports)
    return {"comparisons": len(reports), "regressions": [k for k, v in reports.items() if not v["passed"]]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tevox", required=True, type=Path)
    p.add_argument("--baseline", type=Path, help="original alpha.2 executable (defaults to --inference legacy)")
    p.add_argument("--output", type=Path, required=True, help="new output directory")
    p.add_argument("--split", choices=SPLITS, default="development")
    p.add_argument("--old-suite", action="store_true", help="also compare 36 original simulation pairs")
    args = p.parse_args()
    args.tevox = args.tevox.resolve(strict=True)
    args.output = args.output.resolve()
    if args.baseline:
        args.baseline = args.baseline.resolve(strict=True)
    args.output.mkdir(parents=True, exist_ok=False)
    inputs = args.output / "inputs"
    cases = generate(inputs, args.split)
    files = inventory(inputs)
    if lock_id(files) != LOCKS[args.split]:
        raise ValueError("simulation inputs or labels differ from the frozen design")
    binary_files = [args.tevox] + ([args.baseline] if args.baseline else [])
    code = [Path(__file__), HERE / "challenge_design.py", Path(benchmark.__file__),
            Path(synthetic_suite.__file__)] + binary_files
    hashes = {str(p): digest(p) for p in code}
    lock = args.output / "freeze.json"
    save(lock, {"design": DESIGN, "split": args.split, "seeds": cases, "sha256": files,
                "input_lock": lock_id(files), "code_and_executables": hashes,
                "comparisons": COMPARISONS, "minimum_relative_error_reduction": MIN_REDUCTION,
                "paired_bootstrap_replicates": BOOTSTRAP, "python": sys.version})
    snapshot = digest(lock)
    reports = {}
    for name, case in cases.items():
        modes = ("legacy_plain", "v2_plain") if case.get("secondary") else MODES
        reports[name] = {mode: run_case(args, inputs / name, mode, args.output / "runs" / name / mode)
                         for mode in modes}
    comparison = {name: compare(batch_values(reports, args.split, base),
                                batch_values(reports, args.split, candidate))
                  for name, (base, candidate) in COMPARISONS.items()}
    checks = acceptance(comparison)
    result = {"scope": "CONTROLLED_SIMULATION_ONLY", "design": DESIGN, "split": args.split,
              "input_lock": lock_id(files), "freeze_sha256": snapshot, "batches": len(SPLITS[args.split]),
              "cases": len(cases) - 1, "comparisons": comparison, "checks": checks,
              "diagnostics": diagnostics(reports, args.split),
              "dense_secondary": {mode: run["metrics"] for mode, run in reports["dense"].items()}}
    if args.old_suite:
        result["old_suite"] = original_suite(args)
        checks["old_suite"] = not result["old_suite"]["regressions"]
    if (files != inventory(inputs) or snapshot != digest(lock)
            or any(digest(Path(p)) != expected for p, expected in hashes.items())):
        raise ValueError("input, truth, code, executable or freeze changed during benchmark")
    result["status"] = ("DEVELOPMENT_ONLY" if args.split == "development"
                        else "PASS" if all(checks.values()) else "FAIL")
    save(args.output / "runs.json", reports)
    result["runs_sha256"] = digest(args.output / "runs.json")
    save(args.output / "summary.json", result)
    print(json.dumps({"status": result["status"], "checks": checks,
                      "primary": comparison["primary"]["b_cubed_f1"]}, indent=2))
    return int(result["status"] == "FAIL")


if __name__ == "__main__":
    sys.exit(main())

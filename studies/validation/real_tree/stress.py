#!/usr/bin/env python3
"""Replay the synthetic development stress cases through both tevox-tree CLIs."""

from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory


SCRIPTS = Path(__file__).resolve().parents[3] / "scripts"
SCENARIOS = ("noise", "lib", "burst", "burst_lib", "lib_bias",
             "null_burst_lib", "null_lib_bias")
METHODS = ("jaccard", "quartet")
SIZES = (4, 6, 8)
REPLICATES = 8
FLAGS = ["--bootstrap", "50", "--min-support", "70", "--seed", "17"]
ENCODING = {"1": ("PRESENT_ANNOTATED", "true", 1),
            "P": ("PRESENT_UNANNOTATED", "true", 0),
            "0": ("EMPTY_SITE_CONFIRMED", "true", 0),
            "?": ("UNRESOLVED", "false", 0)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def split(left, right):
    # The synthetic labels are single letters. Store just the canonical side.
    return min(("".join(sorted(left)), "".join(sorted(right))), key=lambda s: (len(s), s))


def simulate(path, n, rep, scenario):
    rng = random.Random(f"topo:{rep}:{n}")
    names = "ABCDEFGH"[:n]
    group = set(rng.sample(names, n // 2))
    clades = [frozenset(g) for g in names]
    pending = clades[1:]
    while len(pending) > 1:
        a = pending.pop(rng.randrange(len(pending)))
        b = pending.pop(rng.randrange(len(pending)))
        clades.append(a | b)
        pending.append(a | b)
    if scenario.startswith("null"):
        clades = clades[:n]
    tips = frozenset(names)
    truth = {split(c, tips - c) for c in clades if 2 <= len(c) <= n - 2}
    loci = 0
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(("locus_id", "genome_id", "state", "claimable", "copy_count"))
        for clade in clades + [tips]:
            count = 150 if clade == tips else 35 if len(clade) > 1 else 50
            if "burst" in scenario and len(clade) == 1 and clade & group:
                count *= 25
            # Fixed draws per cell keep the same latent observations paired
            # across scenarios, even when detection or retention changes.
            r = random.Random(f"events:{rep}:{n}:{sorted(clade)}")
            for _ in range(count):
                library = r.random() < .5
                discovered = False
                pattern = []
                for g in names:
                    detect, rescue, fail, mask, error = (r.random() for _ in range(5))
                    matched = (g in group) == library
                    probability = (.92 if matched else .08) if "lib" in scenario else .85
                    value = "0"
                    if g in clade:
                        if detect < probability:
                            value = "1"
                            discovered = True
                        elif rescue < .5:
                            value = "P"
                        elif "bias" not in scenario or fail >= .30:
                            value = "?"
                    if mask < .15:
                        value = "?"
                    if value != "?" and error < .012:
                        value = "1" if value == "0" else "0"
                    pattern.append(value)
                if discovered:
                    loci += 1
                    for g, value in zip(names, pattern):
                        writer.writerow((f"L{loci}", g, *ENCODING[value]))
    return names, truth, loci


def run_cli(tool, states, method, names, digest, loci):
    cmd = [sys.executable, "-B", str(tool), "--states", states.name,
           "--method", method, *FLAGS, "-o", method]
    proc = subprocess.run(cmd, cwd=states.parent, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    report = json.loads((states.parent / (method + ".tree.json")).read_text(encoding="utf-8"))
    if (report["input_sha256"] != digest or report["matrix_loci"] != loci
            or report["options"]["method"] != method or report["taxa"] != list(names)):
        raise RuntimeError("CLI processed unexpected input or options")
    path = states.parent / (method + ".splits.tsv")
    if report["output_sha256"][".splits.tsv"] != sha(path):
        raise RuntimeError("split checksum mismatch")
    retained = set()
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["retained"] == "false":
                continue
            left, right = (set(row[key].split(",")) for key in ("side_a", "side_b"))
            if (row["retained"] != "true" or min(len(left), len(right)) < 2
                    or left & right or left | right != set(names)):
                raise RuntimeError("invalid retained split")
            retained.add(split(left, right))
    if len(retained) != report["retained_splits"]:
        raise RuntimeError("retained split count mismatch")
    return retained


def main():
    results = dict(scope="CONTROLLED_SYNTHETIC_STRESS", seen_during_development=True,
                   cli_flags=FLAGS, sizes=SIZES, replicates=REPLICATES,
                   source_sha256={}, summary={}, cases={})
    with TemporaryDirectory() as tmp:
        # Pin one byte-for-byte copy of each CLI source for the entire replay.
        root = Path(tmp)
        for filename in ("tevox_tree.py", "tevox_nj.py", "tevox_quartets.py"):
            target = root / filename
            target.write_bytes((SCRIPTS / filename).read_bytes())
            results["source_sha256"][filename] = sha(target)
        for scenario in SCENARIOS:
            totals = {m: Counter() for m in METHODS}
            for n in SIZES:
                for rep in range(REPLICATES):
                    with TemporaryDirectory(dir=root) as work:
                        states = Path(work) / "states.tsv"
                        names, truth, loci = simulate(states, n, rep, scenario)
                        digest = sha(states)
                        case = dict(truth=sorted(truth), loci=loci, input_sha256=digest)
                        for method in METHODS:
                            estimate = run_cli(root / "tevox_tree.py", states, method,
                                               names, digest, loci)
                            case[method] = sorted(estimate)
                            totals[method].update(cases=1, expected=len(truth),
                                                  correct=len(estimate & truth),
                                                  missed=len(truth - estimate),
                                                  false_positive=len(estimate - truth),
                                                  false_positive_cases=int(bool(estimate - truth)),
                                                  unresolved_cases=int(not estimate))
                        results["cases"][f"{scenario}/n{n}/r{rep}"] = case
            results["summary"][scenario] = totals
            print(scenario, totals, file=sys.stderr, flush=True)
    print(json.dumps(results, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()

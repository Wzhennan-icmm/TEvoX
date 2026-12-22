#!/usr/bin/env python3
"""Compare full legacy/v2 pairs on frozen GIAB/CAST PCR labels or Arabidopsis controls.

Example (omit either pair if its full inputs have not been restored):
  python3 studies/validation/external_v2.py --human h/legacy h/v2 \
      --mouse m/legacy m/v2 --output external.json

Use native result prefixes. The two FASTAs, BEDs and exact PAF at the paths
recorded by each run must still be accessible. A different assembly, partial
run or realigned subset does not reproduce the archived whole-pair experiment.
Use --arabidopsis LEGACY_PREFIX V2_PREFIX for a paired, unlabelled comparison.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import giab_empty_truth
import mouse_pcr_truth
from verify_completed import checksum


RESULTS = Path(__file__).resolve().parent / "results"
PAIRS = {
    "human": ("chm13", "hg002_mat", "truth/giab/truth.tsv", giab_empty_truth),
    "mouse": ("c57", "cast", "mouse-pcr-truth-final.json", mouse_pcr_truth),
    "arabidopsis": ("nyl7", "sq1", None, None),
}


def frozen(relative):
    path = RESULTS / relative
    index = json.loads((RESULTS / "evidence-sha256.json").read_text())["files"]
    if checksum(path) != index[relative]["sha256"]:
        raise ValueError(f"modified frozen evidence: {relative}")
    return path


def reference(pair):
    integrity = json.loads(frozen("final-cohort-integrity.json").read_text())
    cohort, = [r for r in integrity["runs"] if Path(r["directory"]).name == pair]
    archive = json.loads(frozen(f"cohort/{pair}/archive.json").read_text())
    files = {r["path"]: r["sha256"] for r in cohort["files"]}
    files.update({r["plain"]: r["plain_sha256"] for r in archive["files"]})
    base = Path(cohort["directory"])
    expected = {}
    for genome in PAIRS[pair][:2]:
        expected[genome] = {
            "assembly": files[str(base / genome / "genome.fa")],
            "te_annotation": files[str(base / genome / "repeats.bed")],
        }
    return expected, files[str(base / "alignment.eqx.paf")], cohort["counts"]["decisions"]


def verify(prefix, mode, pair, cache):
    marker = Path(f"{prefix}.run.json")
    run = json.loads(marker.read_text())
    config = run["config"].copy()
    schema_version = {"legacy": "1.2.0", "v2": "1.3.0"}[mode]
    if (run["schema_version"] != schema_version or config.pop("inference", "legacy") != mode
            or config.pop("dna_synteny", False)):
        raise ValueError(f"{prefix}: expected {mode} pair mode without synteny")
    expected, paf, total = reference(pair)
    if (run["software"] != "TEvoX" or run["counts"]["decisions"] != total
            or [g["genome_id"] for g in run["genomes"]] != list(expected)):
        raise ValueError(f"{prefix}: wrong genomes, direction or decision count")
    needed = set()
    for g in run["genomes"]:
        for role, digest in expected[g["genome_id"]].items():
            field = "fasta" if role == "assembly" else role
            if g[field + "_sha256"] != digest:
                raise ValueError(f"{prefix}: unexpected {field} for {g['genome_id']}")
            needed.add((role, g[field], digest))
    align, = [f for f in run["input_files"] if f["role"] == "alignment"]
    needed.add(("alignment", align["path"], paf))
    inputs = [(f["role"], f["path"], f["sha256"]) for f in run["input_files"]]
    if len(inputs) != 5 or set(inputs) != needed:
        raise ValueError(f"{prefix}: input inventory differs from frozen pair")
    for _, path, digest in inputs:
        file = Path(path)
        st = file.stat()
        key = (file.resolve(), st.st_size, st.st_mtime_ns, st.st_ctime_ns)
        if key not in cache:
            cache[key] = checksum(file)
        if cache[key] != digest:
            raise ValueError(f"changed input: {file}")
    name, = [n for n in run["outputs"] if n in ("decisions.tsv", "decisions.tsv.gz")]
    decisions = Path(f"{prefix}.{name}")
    opener = gzip.open if name.endswith(".gz") else open
    schema = (run["schema_version"] + "\t").encode()
    with opener(decisions, "rb") as stream:
        if not stream.readline().startswith(b"schema_version\t"):
            raise ValueError(f"{prefix}: missing decision header")
        count = 0
        for row in stream:
            if not row.startswith(schema):
                raise ValueError(f"{prefix}: mismatched decision schema")
            count += 1
        if count != total:
            raise ValueError(f"{prefix}: truncated or mismatched decisions")
    return config, decisions, checksum(marker)


def control(prefixes, checks):
    """Compare decisions by observed source fragment, without inferring truth."""
    runs, states = {}, []
    for prefix, (_, table, marker_hash) in zip(prefixes, checks):
        run = json.loads(Path(f"{prefix}.run.json").read_text())
        mode = run["config"].get("inference", "legacy")
        opener = gzip.open if table.suffix == ".gz" else open
        with opener(table, "rt") as stream:
            rows = {(r["source_genome_id"], r["source_te_id"], r["target_genome_id"]): r
                    for r in csv.DictReader(stream, delimiter="\t")}
        if len(rows) != run["counts"]["decisions"]:
            raise ValueError("duplicate decision")
        states.append(rows)
        runs[mode] = {
            "version": run["version"], "run_sha256": marker_hash,
            "decisions_sha256": checksum(table), "loci": run["counts"]["loci"],
            "claimable": sum(r["claimable"] == "true" for r in rows.values()),
            "decision_states": Counter(r["legacy_state"] for r in rows.values()),
        }
    old, new = states
    if old.keys() != new.keys():
        raise ValueError("decision universes differ")
    changed = [k for k in old if old[k]["legacy_state"] != new[k]["legacy_state"]]
    genomes, paf, _ = reference("arabidopsis")
    return {
        "scope": "Unlabelled Arabidopsis state comparison. Changes cannot establish accuracy.",
        "inputs": genomes, "paf_sha256": paf,
        "settings": checks[0][0], "runs": runs, "decisions": len(old),
        "changed": len(changed),
        "transitions": Counter(old[k]["legacy_state"] + "->" + new[k]["legacy_state"]
                               for k in changed),
        "v2_reasons_for_changed_states": Counter(new[k]["decision_code"] for k in changed),
    }


def compare(pair, prefixes):
    cache = {}
    modes = ("legacy", "v2")
    checks = [verify(prefix, mode, pair, cache) for prefix, mode in zip(prefixes, modes)]
    if checks[0][0] != checks[1][0]:
        raise ValueError(f"{pair}: differing settings beyond inference mode")
    if pair == "arabidopsis":
        return control(prefixes, checks)
    _, _, labels, evaluator = PAIRS[pair]
    truth = frozen(labels)
    reports = {}
    with TemporaryDirectory() as tmp:
        for mode, (_, decisions, marker_hash) in zip(modes, checks):
            output = Path(tmp) / f"{mode}.json"
            evaluator.evaluate(argparse.Namespace(truth=truth, decisions=decisions, output=output))
            report = json.loads(output.read_text())
            if report["matched_decisions"] != report["truth_fragments"]:
                raise ValueError(f"{mode}: missing decision rows in {pair}")
            report["run_sha256"] = marker_hash
            reports[mode] = report
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for pair in PAIRS:
        parser.add_argument("--" + pair, nargs=2, metavar=("LEGACY_PREFIX", "V2_PREFIX"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    selected = {p: getattr(args, p) for p in PAIRS if getattr(args, p)}
    if not selected:
        parser.error("supply --human, --mouse or --arabidopsis")
    results = {p: compare(p, prefixes) for p, prefixes in selected.items()}
    with args.output.open("x") as out:
        json.dump(results, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Post hoc leave-one-tip-out diagnostics on a filtered six-fly matrix.

Only columns are removed. No row is re-filtered or imputed. All six unrooted
trees are fixed before any comparison with the externally supplied reference.
"""
import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
sys.path.insert(0, str(HERE.parent))
import tevox_tree as tree
from real_tree.score import score

TAXA = ("dm6", "droAna2", "droEre1", "droSec1", "droSim1", "droYak2")
SETTINGS = dict(method="quartet", quartet_coverage="tips", min_quartet_votes=3,
                bootstrap=200, seed=17, min_support=70, min_union=1)


def read_matrix(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        columns = next(reader, [])
        if (len(columns) != 7 or columns[0] != "locus_id"
                or set(columns[1:]) != set(TAXA)):
            raise ValueError("expected locus_id and six distinct fly assembly columns")
        indices = [columns.index(name) for name in TAXA]
        matrix = {}
        for line, row in enumerate(reader, 2):
            if (len(row) != 7 or row[0] in ("", ".") or row[0] in matrix
                    or any(cell not in ("1", "0", "?") for cell in row[1:])):
                raise ValueError(f"invalid matrix row or duplicate locus at line {line}")
            matrix[row[0]] = "".join(row[i] for i in indices)
        if not matrix:
            raise ValueError("empty matrix")
        return matrix


def infer(matrix, remove, output):
    i = TAXA.index(remove)
    taxa = [name for name in TAXA if name != remove]
    subset = {key: row[:i] + row[i + 1:] for key, row in matrix.items()}
    result, _, _, _, _, branches, support, retained = tree.analyse(
        taxa, subset, argparse.Namespace(**SETTINGS))
    newick = tree.nj.newick(taxa, retained, support)
    prefix = output / ("drop-" + remove)
    prefix.with_suffix(".tree.nwk").write_text(newick + "\n", encoding="utf-8")
    splits = list(tree.quartet_split_rows(taxa, branches, support, retained))
    tree.write_table(prefix.with_suffix(".splits.tsv"), splits)
    if remove == "droAna2":
        prefix.with_suffix(".tree.svg").write_text(
            tree.tree_svg(taxa, retained, support, None), encoding="utf-8")
    print(remove, newick, flush=True)
    return dict(omitted=remove, newick=newick,
                splits=[dict(zip(splits[0], row)) for row in splits[1:]], run=result)


def run(path, output, reference):
    digest = tree.sha256(path)
    matrix = read_matrix(path)
    if digest != tree.sha256(path):
        raise ValueError("input changed during parsing")
    output.mkdir(parents=True, exist_ok=False)
    results = [infer(matrix, tip, output)
               for tip in sorted(TAXA, key=lambda t: (t != "droAna2", t))]
    rows = [("omitted", "loci", "informative_loci", "decisive_quartets", "reference_splits",
             "correct", "conflicting", "missed", "rf", "status", "newick")]
    for item in results:
        stats = score(reference, item["newick"])
        if stats["excluded_reference_taxa"] != [item["omitted"]]:
            raise ValueError("expected the reference for exactly the original six taxa")
        item["score"] = stats
        report = item["run"]
        rows.append((item["omitted"], len(matrix), report["informative_loci"],
                     report["quartets"]["quartets_decisive"], stats["reference_splits"],
                     stats["true_positive"], len(stats["conflicting_sides"]),
                     stats["false_negative"], stats["rf_distance"], report["status"], item["newick"]))
    tree.write_table(output / "summary.tsv", rows)
    report = dict(design="POST_HOC_LEAVE_ONE_TIP_OUT", original_taxa=TAXA, matrix_sha256=digest,
                  version=tree.VERSION, options=SETTINGS, loci=len(matrix), results=results)
    (output / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="new output directory")
    parser.add_argument("--reference", required=True, help="six-taxon Newick, used in scoring only")
    args = parser.parse_args()
    run(args.matrix, args.output, args.reference)

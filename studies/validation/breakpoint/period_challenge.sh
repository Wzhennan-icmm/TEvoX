#!/bin/bash
# Generate both test libraries outside the validation package.
set -euo pipefail
raw=$1
out=$2
s=studies/validation/breakpoint
mkdir -p "$raw" "$out"
for panel in sim holdout;do
    x="$raw/$panel"
    python3 -B "$s/period_sim.py" "$x" "$panel"
    args=(--alleles "$x/alleles.tsv" --library "$x/library.fa" --families "$x/members.tsv" --exclude-refs "$x/exclude.txt")
    python3 -B scripts/tevox_ultrashort.py "${args[@]}" --output "$x/base"
    python3 -B scripts/tevox_period.py "${args[@]}" --ultrashort "$x/base" --output "$out/$panel"
    cp "$x/truth.tsv" "$out/$panel-truth.tsv"
done

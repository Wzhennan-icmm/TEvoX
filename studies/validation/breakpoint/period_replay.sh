#!/bin/bash
# From the tevox repository root, with a complete period archive.
set -euo pipefail
src=$1
out=$2
s=studies/validation/breakpoint
mkdir "$out"
for panel in trim real recut strict genome sim holdout;do
    python3 -B scripts/tevox_period.py --replay "$src/$panel" --output "$out/$panel"
    diff -qr "$src/$panel" "$out/$panel"
done
python3 -B "$s/period_score.py" "$src" "$out"
for name in performance counts focus;do
    cmp "$src/$name.tsv" "$out/$name.tsv"
done

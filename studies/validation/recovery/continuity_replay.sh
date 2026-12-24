#!/usr/bin/env bash
set -euo pipefail
src=${1:?validation directory}
out=${2:?new output directory}
mkdir "$out"
for panel in near far long join broken duplicate markers interrupted intact inserted doubled replaced unrelated divergent divergent_break spaced spaced_break;do
    python3 -B scripts/tevox_continuity.py --replay "$src/$panel" --output "$out/$panel"
    diff -qr "$src/$panel" "$out/$panel"
done
python3 -B studies/validation/recovery/continuity_score.py score "$src" "$out"
cmp "$src/performance.tsv" "$out/performance.tsv"
cmp "$src/comparisons.tsv" "$out/comparisons.tsv"

#!/usr/bin/env bash
set -euo pipefail
input=$1
out=$2
mkdir "$out"
cp "$input"/{truth,mosaic}.tsv "$out/"
for panel in real single sim pair; do
    python3 -B scripts/tevox_ultrashort.py --replay "$input/$panel" --output "$out/$panel"
done
python3 -B studies/validation/origin/ultra_score.py "$out"
python3 -B studies/validation/origin/ultra_compare.py "$out"

#!/usr/bin/env bash
# Source directories for expanded S, original U, their mosaic outputs, and new work.
set -euo pipefail
short=$1
long=$2
work=$5
s=studies/validation/origin
mkdir "$work"
python3 -B "$s/ultra_prepare.py" "$@"
sim="$work/simraw"
out="$work/bundle"
mkdir "$out"
"${CXX:-c++}" -std=c++17 -O3 scripts/tevox_ultrashort_scan.cpp -o "$work/scan"
scan=(python3 -B scripts/tevox_ultrashort.py --scanner "$work/scan")
"${scan[@]}" --alleles "$work/raw/alleles.tsv" --audit "$work/raw/summary.tsv" \
    --library "$long/library.fa" --exclude-refs "$long/exclude.txt" --output "$out/real"
base=(--alleles "$sim/alleles.tsv" --library "$sim/library.fa" --exclude-refs "$sim/exclude.txt")
python3 -B scripts/tevox_mosaic.py "${base[@]}" --controls "$sim/controls.fa" --output "$work/simcheck"
for mode in sim single; do
    flags=()
    if [ "$mode" = single ]; then flags+=(--single); fi
    "${scan[@]}" "${base[@]}" --audit "$work/simcheck/summary.tsv" \
        --output "$out/$mode" "${flags[@]}"
done
cp "$sim/truth.tsv" "$out/"
cp "$work/simcheck/summary.tsv" "$out/mosaic.tsv"
python3 -B "$s/ultra_score.py" "$out"
"${scan[@]}" --single --alleles "$work/raw/alleles.tsv" --audit "$work/raw/summary.tsv" \
    --library "$long/library.fa" --exclude-refs "$long/exclude.txt" --output "$out/pair"
python3 -B "$s/ultra_compare.py" "$out"

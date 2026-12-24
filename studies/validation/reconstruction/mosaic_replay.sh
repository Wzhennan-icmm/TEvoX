#!/usr/bin/env bash
set -euo pipefail
d=$1
out=$2
mkdir "$out"
for p in real sim; do
    python3 -B scripts/tevox_mosaic.py --replay "$d/$p" --output "$out/$p"
    diff -qr "$d/$p" "$out/$p"
done
python3 -B studies/validation/reconstruction/mosaic_report.py "$d" "$out"
for f in scores accuracy outcomes; do
    cmp "$out/$f.tsv" "$d/$f.tsv"
done
echo 'Mosaic homology and simulation results reproduced'
python3 -B studies/validation/reconstruction/mosaic_short.py score "$d" "$out"
for f in short short-loci; do
    cmp "$out/$f.tsv" "$d/$f.tsv"
done
echo 'Historical short-word checks reproduced'

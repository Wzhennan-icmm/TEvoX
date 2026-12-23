#!/usr/bin/env bash
# Alpha.12 TE archive contains PAFs and precomputed pairwise flank orientations.
set -euo pipefail
data=$1
out=$2
s=studies/validation/bridge
mkdir -p "$(dirname "$out")"
mkdir "$out"
python3 -B "$s/te_assess.py" empty --panel "$data/empty" --original "$data/original" \
    --dual "$data/dual" --merged "$data/masks" --replay "$data/joined" --output "$out/joined"
python3 -B "$s/te_assess.py" relatives --panel "$data/carriers" --family "$data/family/loci.tsv" \
    --replay "$data/relatives" --output "$out/relatives"
python3 -B "$s/te_follow.py" --empty "$out/joined" --dual "$data/dual" \
    --merged "$data/masks" --replay "$data/follow" --output "$out/follow"
for k in joined relatives follow; do
    diff -qr "$data/$k" "$out/$k"
done
python3 -B "$s/te_summary.py" "$data" "$out/summary.tsv"
cmp "$out/summary.tsv" "$data/summary.tsv"
echo "TE checks reproduced"

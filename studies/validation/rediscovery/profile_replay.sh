#!/bin/bash
# Run from the repository root. The reference map is replayed by family_replay.sh.
set -euo pipefail
src=$1
out=$2
members=${3:-"$src/../family/real/members.tsv"}
mkdir -p "$out/baseline"
for arm in real trim recut; do
    for prefix in '' baseline/; do
        python3 -B scripts/tevox_ultrashort.py --replay "$src/$prefix$arm" --output "$out/$prefix$arm"
        cmp "$src/$prefix$arm/summary.tsv" "$out/$prefix$arm/summary.tsv"
    done
done
cp "$src"/baseline/*.tsv "$out/baseline/"
python3 -B "$(dirname "$0")/profile_score.py" score "$out" "$members"
for f in comparison changes performance; do
    cmp "$src/$f.tsv" "$out/$f.tsv"
done

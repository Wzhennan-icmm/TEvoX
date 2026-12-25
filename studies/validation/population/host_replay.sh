#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/host_score.py" forward "$src" "$out"
python3 -B "$s/host_score.py" reverse "$src" "$out"
python3 -B "$s/host_extended.py" score "$src" "$out"
python3 -B "$s/host_competition.py" score "$src" "$out"
python3 -B "$s/host_phase.py" compare "$src" "$out"
for name in junctions anchors audit returns extension competitors read_contrast markers contrast sensitivity; do
    cmp "$src/$name.tsv" "$out/$name.tsv"
done
echo "Long-arm projections, competitor, flanking marker and permutation checks matched."

#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 2 ]; then
    echo "Usage: bash $0 BUNDLE NEWOUT" >&2
    exit 2
fi
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
mkdir "$2"
for name in marina simulation; do
    python3 -B "$root/scripts/tevox_structural.py" --replay "$1/$name" --output "$2/$name"
    for file in features arms anchors blocks projections summary sensitivity; do
        cmp "$1/$name/$file.tsv" "$2/$name/$file.tsv"
    done
done
python3 -B "$here/ancestral_evaluate.py" "$1" "$2"
cmp "$1/metrics.tsv" "$2/metrics.tsv"
cat "$2/marina/summary.tsv"
awk -F '\t' 'NR==1||$2=="all"' "$2/metrics.tsv"

#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/outer_score.py" "$src" "$out"
for f in flanks long summary quality; do
    cmp "$src/$f.tsv" "$out/$f.tsv"
done
echo 'Pao flank and long-hit diagnostics matched.'

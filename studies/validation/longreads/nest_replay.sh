#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/nest_score.py" "$src" "$out"
python3 -B "$s/nest_compare.py" score "$src" "$out"
for table in copies flanks summary homology; do
    cmp "$src/$table.tsv" "$out/$table.tsv"
done
echo 'Pao sequence and outer-arm projection diagnostics matched.'

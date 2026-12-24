#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
for variant in '' /extended /target_pair; do
    python3 -B "$s/../../../scripts/tevox_graph.py" --replay "$src$variant" --output "$out$variant"
    for table in anchors paths sample summary network; do
        cmp "$src$variant/$table.tsv" "$out$variant/$table.tsv"
    done
done
cmp "$src/brackets.tsv" "$src/extended/brackets.tsv"
cmp "$src/anchors.tsv" "$src/extended/anchors.tsv"
cmp <(awk -F '\t' '$4=="external"' "$src/paths.tsv") <(awk -F '\t' '$4=="external"' "$src/extended/paths.tsv")
echo 'Cross-species single-path graph decisions matched for all boundary conventions.'
cmp "$src/brackets.tsv" "$src/target_pair/brackets.tsv"
cmp "$src/anchors.tsv" "$src/target_pair/anchors.tsv"
cmp "$src/extended/extensions.tsv" "$src/target_pair/extensions.tsv"
cmp <(awk -F '\t' '$4=="external"' "$src/paths.tsv") <(awk -F '\t' '$4=="external"' "$src/target_pair/paths.tsv")

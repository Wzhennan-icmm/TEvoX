#!/usr/bin/env bash
set -euo pipefail
v=${1:?validation archive}
out=${2:?new directory}
s=studies/validation/recovery
mkdir "$out"
for item in bridge continuity copies; do
    bash "$s/${item}_replay.sh" "$v/$item" "$out/$item"
done
for item in replicate natural; do
    mkdir "$out/$item"
    if [[ $item == replicate ]]; then
        panels=(matched stress oracle winner genomic longG longR)
    else
        panels=(observed shuffle)
    fi
    for panel in "${panels[@]}"; do
        python3 -B scripts/tevox_replicate.py --replay "$v/$item/$panel" --output "$out/$item/$panel"
        diff -qr "$v/$item/$panel" "$out/$item/$panel"
    done
done
python3 -B "$s/natural.py" score "$v/natural" "$out/natural"
cmp "$v/natural/performance.tsv" "$out/natural/performance.tsv"
for script in replicate_study replicate_live; do
    python3 -B "$s/$script.py" score "$v/replicate" "$out/replicate"
done
for f in performance changes legacy_counts; do
    cmp "$v/replicate/$f.tsv" "$out/replicate/$f.tsv"
done
python3 -B "$s/ledger.py" score "$v" "$out"
for f in loci host; do cmp "$v/$f.tsv" "$out/$f.tsv"; done
echo 'All host, copy and locus summaries reproduced.'

#!/usr/bin/env bash
# Run from repository root. The archive contains no base sequences.
set -euo pipefail
src=${1:?genome archive directory}
d=${2:?new output directory}
s=studies/validation/rediscovery
python3 -B scripts/tevox_discover.py --replay "$src" --output "$d"
python3 -B "$s/genome_rescue.py" verify "$d" "$src/rescue" "$d/rescue"
python3 -B "$s/genome_overlap.py" compare "$d" "$src/overlap" "$d/overlap"
for f in calls votes coords summary rescue/{alignments,results,coords} overlap/{transfers,projected,overlaps,totals}; do
    cmp "$src/$f.tsv" "$d/$f.tsv"
done
python3 -B "$s/genome_unilateral.py" score "$d" "$src/one" "$d/one"
python3 -B "$s/genome_overlap.py" compare "$d" "$src/overlap" "$d/one" one
for f in calls coords overlaps totals; do
    cmp "$src/one/$f.tsv" "$d/one/$f.tsv"
done

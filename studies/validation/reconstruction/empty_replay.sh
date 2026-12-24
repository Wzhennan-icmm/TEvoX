#!/usr/bin/env bash
# Recalculate anchor assignments, scores, returns, groups and controls.
set -euo pipefail
s=studies/validation/reconstruction
d=$1
out=$2
mkdir "$out"
python3 -B "$s/empty.py" "$d" "$out"
python3 -B "$s/empty_score.py" "$d" "$out"
python3 -B "$s/empty_sim.py" "$d" "$out"
for stem in diagnostics distal calls heldout control outgroups focus loci overview species elegans plus simdetail simulation; do
    cmp "$d/$stem.tsv" "$out/$stem.tsv"
done
echo "Independent distal and proximal site evidence reproduced"

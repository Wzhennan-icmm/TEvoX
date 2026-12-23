#!/usr/bin/env bash
set -euo pipefail
d=$1
out=$2
s=studies/validation/ancestor
mkdir "$out"
for panel in old gaps long single islands extra network simulation; do
    python3 -B scripts/tevox_denovo.py --replay "$d/$panel" --output "$out/$panel"
    diff -qr "$d/$panel" "$out/$panel"
done
python3 -B "$s/denovo_score.py" "$d" "$out"
python3 -B "$s/denovo_overlap.py" "$d/islands.tsv" "$d/positions/all.tsv" "$d/positions/gaps.tsv" "$out/overlap.tsv"
python3 -B "$s/denovo_follow.py" "$d" "$out"
python3 -B "$s/denovo_rna.py" summarize "$d" "$out"
python3 -B "$s/denovo_ltr.py" "$d" "$out"
python3 -B "$s/denovo_veto.py" "$d" "$out"
for name in summary accuracy overlap review homology calibration ltr-review; do cmp "$d/$name.tsv" "$out/$name.tsv"; done
echo "Reference-free repeat and host review reproduced"

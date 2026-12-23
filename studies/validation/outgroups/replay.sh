#!/usr/bin/env bash
# Replay the archived observations without FASTA downloads or new alignments.
set -euo pipefail
v=$1
work=$2
s=studies/validation/outgroups
base="$v/baseline"
mkdir "$work"
(cd "$v" && sha256sum -c SHA256SUMS > /dev/null)
echo "Reconstructing joint matrices, fits and stress tests"
python3 -B "$s/study.py" --baseline "$base" --data "$v" --reciprocal --output "$work/study"
diff -qr "$v/study" "$work/study"
echo "Replaying nonoverlapping reciprocal flanks"
python3 -B scripts/tevox_reciprocal.py --templates "$base/short/calls.tsv" \
    --templates "$base/indels/calls.tsv" --calls "$v/locate/calls.tsv" \
    --replay "$v/reciprocal" --output "$work/reciprocal"
python3 -B "$s/reverse.py" --baseline "$base" --data "$v" --replay "$v/back" --output "$work/back"
for f in "$work"/{back,reciprocal}/*.tsv; do cmp "$f" "$v/${f#"$work"/}"; done
echo "Replaying forward projections and the coordinate-only corrections"
bash "$s/locate.sh" "$base" "$v/masks/droAna2.bed" "$work"
python3 -B "$s/locate_fixed.py" "$base" "$v/masks" "$work/locate-fixed"
python3 -B "$s/locate_fixed.py" "$base" "$v/masks" "$work/locate-fixed-k11" --original
python3 -B "$s/locate_compare.py" "$work" "$work" "$work/locate-summary-fixed.tsv" --fixed
python3 -B "$s/locate_holdout.py" "$base" "$v/locate-holdout" "$work/locate-check-all"
for k in locate locate-distal locate-k11 locate-k15 locate-fixed locate-fixed-k11 locate-check-all; do
    diff -qr "$v/$k" "$work/$k"
done
for f in locate-summary.tsv locate-summary-fixed.tsv; do cmp "$work/$f" "$v/$f"; done
echo "Checking the original single outgroup"
awk 'NR==FNR {if (FNR>1) seen[$0]=1; next} FNR==1 || ($0 in seen)' \
    "$work/reciprocal/calls.tsv" "$work/locate-distal/calls.tsv" > "$work/both.tsv"
cmp "$v/both.tsv" "$work/both.tsv"
for mode in single single_veto single_both single_both_veto; do
    panel=calls
    path="$work/locate-distal/calls.tsv"
    if [[ "$mode" == *veto* ]]; then panel=veto; fi
    if [[ "$mode" == *both* ]]; then path="$work/both.tsv"; fi
    python3 -B studies/validation/ancient/contrast.py --calls "$base/short/$panel.tsv" \
        --projections "$path" --original --output "$work/$mode"
    diff -qr "$work/$mode" "$v/$mode"
done
echo "Replaying simulation controls"
bash "$s/blind_replay.sh" "$v/blind" "$work/blind"
python3 -B "$s/blind_corrected.py" "$v/blind" "$work/blind-corrected"
for table in "$s"/blind_corrected*.tsv; do cmp "$table" "$work/blind-corrected/$(basename "$table")"; done
echo "Outgroup replay complete"

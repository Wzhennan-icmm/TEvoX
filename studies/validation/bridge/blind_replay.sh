#!/usr/bin/env bash
# Offline rerun from deposited PAFs. Select A, B or C as optional third argument.
set -euo pipefail
s=$(dirname "$0")
archive=$1
output=$2
mkdir -p "$output"
for panel in ${3:-A B C}; do
    case "$panel" in A|B|C) ;; *) echo 'Expected A, B or C' >&2; exit 1;; esac
    folder="$archive/$panel"
    out="$output/$panel"
    mkdir "$out"
    python3 -B "$s/../../../scripts/tevox_locate.py" --templates "$folder/templates.tsv" \
        --paf "droAna2=$folder/direct.k15.paf.gz" --paf "droAna2=$folder/direct.k11.paf.gz" \
        --require-distal --output "$out/base"
    bash "$s/predict.sh" "$folder" "$out"
    for model in base direct bridge_only new; do
        diff -qr "$folder/$model" "$out/$model"
    done
    cp "$folder"/{truth,profiles}.tsv "$out/"
    python3 -B "$s/blind_score.py" "$out" "$out/scored" \
        --method direct="$out/direct/calls.tsv" --method bridge_only="$out/bridge_only/calls.tsv" \
        --method new="$out/new/calls.tsv"
    diff -qr "$folder/scored" "$out/scored"
done

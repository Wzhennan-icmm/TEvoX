#!/usr/bin/env bash
# Input for a fresh run is a root containing C/ and stress/ after predictions.
set -euo pipefail
s=$(dirname "$0")
input=$1
out=$2
if [[ ${3:-} == --replay ]]; then
    mkdir "$out"
    mode=(--replay "$input/fit")
else
    python3 -B "$s/blind_return.py" make "$input/C" "$input/stress" "$out" --model "${3:-new}"
    input=$out
    mode=()
    for g in A B C D positive decoy one_side; do
        mode+=(--fasta "$g=$input/$g.fa")
    done
fi
python3 -B scripts/tevox_reciprocal.py --templates "$input/templates.tsv" --calls "$input/calls.tsv" \
    "${mode[@]}" --output "$out/fit"
python3 -B "$s/blind_return.py" score "$out/fit"
if [[ ${3:-} == --replay ]]; then
    for file in "$out/fit/"*.tsv; do cmp "$file" "$input/fit/$(basename "$file")"; done
fi

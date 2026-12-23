#!/usr/bin/env bash
# Fresh predictions use only simulated inputs, the old run and the alignment tools.
set -euo pipefail
in=$1
out=$2
mode=$3
program=scripts/tevox_ancestor.py
model=${4:-prediction}
if [[ "$model" == tip ]]; then program=studies/validation/ancestor/blind_tip.py; fi
params=(--templates "$in/templates.tsv" --run "$in/multi" --groups "$in/groups.tsv" --target Z)
if [[ "$mode" == --replay ]]; then
    params+=(--replay "$in/$model")
else
    for g in A B C D M N P U V Z; do params+=(--fasta "$g=$in/fasta/$g.fa"); done
    params+=(--aligner "$mode")
fi
python3 -B "$program" "${params[@]}" --jobs 1 --output "$out"

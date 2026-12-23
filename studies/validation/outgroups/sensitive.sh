#!/usr/bin/env bash
# One diagnostic arm only. Compare k10 alone against the original k15+k11
# calls, without pooling seed sets or changing acceptance criteria.
set -euo pipefail
v=$1
fly=$2
mask=$3
out=$4
mkdir "$out"
minimap2 -x asm20 -k10 -w6 -A2 -B3 -O6,26 -E2,1 -m35 -n3 -s50 -p0.5 -N10 \
    -c --eqx -t1 "$fly/droAna2.fa" "$v/panel/queries.fa" 2>"$out/k10.log" | gzip -n > "$out/k10.paf.gz"
templates=(--templates "$v/short/calls.tsv" --templates "$v/indels/calls.tsv")
python3 -B scripts/tevox_locate.py "${templates[@]}" --paf droAna2="$out/k10.paf.gz" \
    --mask droAna2="$mask" --output "$out/locate"
fasta=()
for g in dm6 droAna2 droEre1 droSec1 droSim1 droYak2; do
    fasta+=(--fasta "$g=$fly/$g.fa")
done
python3 -B scripts/tevox_reciprocal.py "${templates[@]}" --calls "$out/locate/calls.tsv" \
    "${fasta[@]}" --jobs 2 --output "$out/reciprocal"

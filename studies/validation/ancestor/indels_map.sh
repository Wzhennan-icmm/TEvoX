#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
fly=$2
external=$3
v=$d/bundle
python3 -B "$s/indels_templates.py" "$v" "$v"
args=()
for g in dm6 droEre1 droYak2 droSec1 droSim1; do
    args+=(--source "$g=$fly/$g.fa")
done
for g in biarmipes suzukii eugracilis takahashii ficusphila elegans santomea orena teissieri; do
    args+=(--target "$g=$external/$g.fa.gz")
done
python3 -B scripts/tevox_locate.py --templates "$v/templates.tsv" "${args[@]}" --target "droAna2=$fly/droAna2.fa" --threads 1 --output "$d/forward"
mkdir "$v/forward"
for f in "$d"/forward/*.paf; do
    gzip -1nc "$f" > "$v/forward/$(basename "$f").gz"
done
cp "$d"/forward/{audit,calls,spans,distal}.tsv "$v/forward/"
args=()
for g in dm6 droEre1 droYak2 droSec1 droSim1 droAna2; do
    args+=(--fasta "$g=$fly/$g.fa")
done
for g in biarmipes suzukii eugracilis takahashii ficusphila elegans santomea orena teissieri; do
    args+=(--fasta "$g=$external/$g.fa.gz")
done
python3 -B scripts/tevox_reciprocal.py --templates "$v/templates.tsv" --calls "$v/forward/calls.tsv" "${args[@]}" --jobs 1 --output "$d/reciprocal"
mkdir "$v/reciprocal"
cp "$d"/reciprocal/*.{tsv,paf} "$v/reciprocal/"
cat "$v/reciprocal/summary.tsv"

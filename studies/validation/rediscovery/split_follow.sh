#!/usr/bin/env bash
set -euo pipefail
scratch=$1
d=$2
script=$(dirname "$0")
python3 -B "$script/split_follow.py" prepare "$scratch/fly" "$d"
for g in dm6 droSim1 droSec1 droYak2 droEre1 droAna2 biarmipes suzukii eugracilis takahashii elegans2 ficusphila kikkawai rhopaloa; do
    file="$scratch/fly/$g.fa"
    if [[ ! -s "$file" ]]; then file="$scratch/a9/polarity/$g.fa.gz"; fi
    if [[ ! -s "$file" ]]; then file="$scratch/a15/genomes/$g.fa.gz"; fi
    echo "Aligning $g"
    minimap2 -xasm20 -t1 -k13 -w7 -c --eqx -m35 -s40 -n3 -N20 -p0.4 "$file" "$d/full.fa" 2>"$d/$g.log" | gzip -1n > "$d/$g.paf.gz"
done

#!/usr/bin/env bash
set -euo pipefail
d=$1
out=$2
s=$(dirname "$0")
mkdir -p "$out"
python3 -B "$s/split_score.py" references "$d" "$3"
gzip -9n -c "$d/anchors.tsv" > "$out/anchors.tsv.gz"
for g in dm6 droYak2 droEre1 droSim1 droSec1; do cp "$d/$g.gz" "$out/"; done
for g in dm6 droYak2 droEre1 droSim1 droSec1 droAna2 biarmipes suzukii eugracilis takahashii elegans2 ficusphila kikkawai rhopaloa droYak2.rev droEre1.rev; do
    cp "$d/$g.paf.gz" "$out/"
done
for db in bodies library excluded; do
    for mode in yes no; do cp "$d/$db.$mode.tsv.gz" "$out/"; done
done
for pair in control.marina_copies control.outer win.outer win.win outer.outer; do
    cp "$d/$pair.tsv.gz" "$out/"
done
for file in meta families consensus outer reverse; do cp "$d/$file.tsv" "$out/"; done

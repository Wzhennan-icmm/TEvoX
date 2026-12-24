#!/usr/bin/env bash
set -euo pipefail
scratch=$1
d=$2
script=$(dirname "$0")
python3 -B "$script/split_follow.py" reverse "$scratch" "$d"
for g in droYak2 droEre1; do
    minimap2 -xasm20 -t1 -k13 -w7 -c --eqx -m35 -s40 -n3 -N20 -p0.4 "$scratch/fly/$g.fa" "$d/reverse.fa" 2>"$d/$g.rev.log" | gzip -1n > "$d/$g.rev.paf.gz"
done

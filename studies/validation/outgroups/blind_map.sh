#!/usr/bin/env bash
set -euo pipefail
s=$(dirname "$0")
d=$1
python3 -B "$s/blind_generate.py" "$d/input" --panel "${2:-A}"
for k in 15 11; do
    w=9
    if [[ $k == 11 ]]; then w=5; fi
    mkdir "$d/k$k"
    minimap2 -x asm20 -k"$k" -w"$w" -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
        "$d/input/genome.fa" "$d/input/query.fa" 2>"$d/k$k/minimap2.log" \
        | gzip -1n >"$d/k$k/droAna2.paf.gz"
done

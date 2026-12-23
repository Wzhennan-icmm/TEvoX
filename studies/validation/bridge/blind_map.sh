#!/usr/bin/env bash
# Prepare the blinded data. Predict with alpha.11 from original templates only.
set -euo pipefail
s=$(dirname "$0")
out=$1
python3 -B "$s/blind_generate.py" "$out" "$2"
for name in direct.k15 direct.k11 bridge.k11; do
    k=11
    w=5
    if [[ "$name" == direct.k15 ]]; then k=15; w=9; fi
    minimap2 -x asm20 -k"$k" -w"$w" -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
        "$out/genome.fa" "$out/${name%%.*}.fa" 2>"$out/$name.log" | gzip -1n > "$out/$name.paf.gz"
done
python3 -B "$s/../../../scripts/tevox_locate.py" --templates "$out/templates.tsv" \
    --paf "droAna2=$out/direct.k15.paf.gz" --paf "droAna2=$out/direct.k11.paf.gz" \
    --require-distal --output "$out/base"

#!/usr/bin/env bash
# New runs need an uncompressed C simulation. Replay uses the archived stress folder.
set -euo pipefail
s=$(dirname "$0")
input=$1
out=$2
if [[ ${3:-} == --replay ]]; then
    mkdir "$out"
else
    python3 -B "$s/blind_stress.py" make "$input" "$out"
    input=$out
    for name in direct.k15 direct.k11 bridge.k11; do
        k=11
        w=5
        if [[ "$name" == direct.k15 ]]; then k=15; w=9; fi
        minimap2 -x asm20 -k"$k" -w"$w" -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
            "$out/genome.fa" "$out/${name%%.*}.fa" 2>"$out/$name.log" | gzip -1n > "$out/$name.paf.gz"
    done
fi
python3 -B scripts/tevox_locate.py --templates "$input/templates.tsv" \
    --paf "droAna2=$input/direct.k15.paf.gz" --paf "droAna2=$input/direct.k11.paf.gz" \
    --require-distal --output "$out/base"
bash "$s/predict.sh" "$input" "$out"
python3 -B "$s/blind_stress.py" score "$input" "$out"
if [[ ${3:-} == --replay ]]; then
    cmp "$input/stress.tsv" "$out/stress.tsv"
    for model in base direct bridge_only new; do
        diff -qr "$input/$model" "$out/$model"
    done
fi

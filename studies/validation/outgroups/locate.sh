#!/usr/bin/env bash
# Full outgroup replay from repository root with the alpha.10 archive.
set -euo pipefail
baseline=$1
bed=$2
work=$3
args=(--templates "$baseline/short/calls.tsv" --templates "$baseline/indels/calls.tsv"
      --mask "droAna2=$bed")
for name in droAna2 eugracilis takahashii ficusphila suzukii biarmipes elegans; do
    args+=(--paf "$name=$baseline/panel/$name.paf.gz")
done
for m in local distal; do
    opt=--allow-local
    dest=locate
    if [[ $m == distal ]]; then opt=--require-distal; dest=locate-distal; fi
    python3 -B scripts/tevox_locate.py "$opt" "${args[@]}" \
        --paf "droAna2=$baseline/outer/droAna2.paf.gz" --output "$work/$dest"
    for k in 15 11; do
        path=panel
        if [[ $k == 11 ]]; then path=outer; fi
        python3 -B scripts/tevox_locate.py "$opt" "${args[@]:0:6}" \
            --paf "droAna2=$baseline/$path/droAna2.paf.gz" --output "$work/locate-k$k/$dest"
    done
done
python3 -B studies/validation/outgroups/locate_compare.py "$baseline" "$work" "$work/locate-summary.tsv"

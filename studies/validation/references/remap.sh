#!/usr/bin/env bash
set -euo pipefail
data=$1
fly=$2
out=$3
mkdir -p "$out"
python3 -B studies/validation/references/prepare.py "$out"
for name in "$data"/GC*.fa; do
    id=$(basename "$name" .fa)
    case $id in
        GCA_047112585.*|GCF_016746365.*) g=Dyak; old=droYak2 ;;
        GCA_047116545.*|GCF_003286155.*) g=Dere; old=droEre1 ;;
        *) continue ;;
    esac
    python3 -B scripts/tevox_remap.py --threads 2 --bed "$out/$g.bed" --source "$fly/$old.fa" \
        --target "$name" --output "$out/$g.${id%%.*}"
done

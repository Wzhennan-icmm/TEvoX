#!/usr/bin/env bash
set -euo pipefail
d=$1
output=$2
mkdir -p "$output"
for arm in strict plus combined; do
    p=$output/$arm
    mkdir "$p"
    python3 -B studies/validation/independent/families.py --evidence "$d/excluded/$arm.tsv" \
        --exclude-family TART_DV --output "$p/families.json" --states "$p/filtered.states.tsv" --matrix "$p/filtered.tsv"
    cmp "$p/families.json" "$d/excluded/$arm.json"
    python3 -B scripts/tevox_tree.py --states "$p/filtered.states.tsv" --method insertion \
        --outgroup droAna2 --seed 41 --bootstrap 2000 --output "$p/tree"
    cmp "$p/filtered.tsv" "$p/tree.matrix.tsv"
    python3 -B studies/validation/real_tree/score.py --tree "$p/tree.tree.nwk" \
        --reference '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));' --output "$p/score.json"
done

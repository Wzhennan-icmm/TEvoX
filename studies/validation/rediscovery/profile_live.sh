#!/bin/bash
# Use matching alpha.16 raw inputs and the reference grouping.
set -euo pipefail
old=$1
lib=$2
fam=$3
out=$4
mkdir "$out"
make ultrashort-scan
for arm in real trim recut; do
    if [[ "$arm" == real ]];then
        raw=$old/ultra/raw
        audit=$raw
    else
        raw=$old/$arm
        audit=$raw/audit
    fi
    python3 -B scripts/tevox_ultrashort.py --alleles "$raw/alleles.tsv" \
        --library "$lib/library.fa" --exclude-refs "$lib/exclude.txt" \
        --families "$fam/members.tsv" --audit "$audit/summary.tsv" --output "$out/$arm"
done

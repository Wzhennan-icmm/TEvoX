#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
p=$2
mkdir -p "$d/bundle"
c++ -std=c++17 -O3 -Wall -Wextra -Werror "$s/indels_scan.cpp" -o "$d/scan"
for non in dm6 droSec1 droSim1; do
    for carrier in droYak2 droEre1; do
        "$d/scan" "$non" "$carrier" < "$p/${non}_${carrier}.paf"
    done
done > "$d/bundle/gaps.tsv"
awk '$5=="droYak2" {print NR,$6,$7,$8}' "$d/bundle/gaps.tsv" > "$d/index"
"$d/scan" check "$d/index" < "$p/droYak2_droEre1.paf" > "$d/bundle/verify.tsv"
wc -l "$d/bundle"/{gaps,verify}.tsv

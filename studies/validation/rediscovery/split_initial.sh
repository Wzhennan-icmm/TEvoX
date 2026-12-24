#!/bin/bash
set -euo pipefail
fly=$1
d=$2
s=$(dirname "$0")
mkdir -p "$d"
c++ -std=c++17 -O3 "$s/split_scan.cpp" -o "$d/scan"
python3 -B "$s/split.py" prepare "$fly" "$d"
for g in dm6 droYak2 droEre1 droSim1 droSec1;do
    "$d/scan" "$fly/$g.fa" droYak2:"$fly/droYak2.fa" droEre1:"$fly/droEre1.fa" < "$d/query.txt" | gzip -1n > "$d/$g.gz"
    printf '%s\t' "$g"
    gzip -cd "$d/$g.gz" | wc -l
done

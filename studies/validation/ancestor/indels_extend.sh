#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
p=$2
v="$d/long/bundle"
mkdir -p "$v"
c++ -std=c++17 -O3 -Wall -Wextra -Werror "$s/indels_extend.cpp" -o "$d/long/extend"
python3 -B "$s/indels_chain.py" "$p" > "$v/extended.tsv"
"$d/long/extend" "$p" < "$v/extended.tsv" > "$v/gaps.tsv"
awk '$5=="droYak2" {print NR,$6,$7,$8}' "$v/gaps.tsv" > "$d/long/index"
"$d/scan" check "$d/long/index" < "$p/droYak2_droEre1.paf" > "$v/verify.tsv"
wc -l "$v"/{extended,gaps,verify}.tsv

#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/reconstruction
raw=$1
markers=$2
genome=$3
out=$4
mkdir "$out"
c++ -std=c++17 -O3 -Wall -Wextra -Werror "$s/micro.cpp" -o "$out/micro"
v=$out/bundle
python3 -B "$s/micro_prepare.py" "$raw" "$markers" "$genome" "$v" > "$out/local.tsv"
"$out/micro" "$raw/library.fa" "$raw/exclude.txt" "$v/hits.tsv" < "$out/local.tsv" > "$v/maxima.tsv"
python3 -B "$s/micro.py" "$v" "$v"

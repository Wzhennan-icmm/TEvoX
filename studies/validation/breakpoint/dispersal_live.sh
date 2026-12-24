#!/bin/bash
set -euo pipefail
base=$1
out=$2
s=$(dirname "$0")
mkdir "$out"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/panel" "$tmp/scan"; rmdir "$tmp"' EXIT
awk -F '\t' '$1~/^(G002961|G003120|G005603|G006043|G003165|G006058|G002427|G001210|G001816|G004922|R000903|R001138|R001218|R001280|R001713)$/ {if($2=="yakuba") y[$1]=$5; else if($2=="erecta") e[$1]=$5}
END{for(k in y)print k,y[k],e[k]}' "$base/a17/genome/alleles.tsv" "$base/a16/trim/alleles.tsv" | LC_ALL=C sort > "$tmp/panel"
test "$(wc -l < "$tmp/panel")" = 15
c++ -std=c++17 -O3 -Wall -Wextra -Werror "$s/dispersal.cpp" -o "$tmp/scan"
for t in dm6 droSim1 droSec1 droAna2 droYak2 droEre1; do
    "$tmp/scan" "$tmp/panel" < "$base/fly/$t.fa" | gzip -n > "$out/$t.tsv.gz"
    echo "$t"
done
python3 -B "$s/dispersal.py" live "$base/fly" "$out"
python3 -B "$s/dispersal.py" score "$out" "$out"

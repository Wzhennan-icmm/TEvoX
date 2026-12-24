#!/bin/bash
# Existing study layout, one thread. Requires both scanner binaries.
set -euo pipefail
b=$1
out=$2
s=studies/validation/breakpoint
v="$b/a17/TEvoX-validation"
lib="$b/a15/mosaic/raw3"
gen="$b/a17/genome"
mkdir -p "$out"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/alleles.tsv" "$tmp/strict.tsv"; rmdir "$tmp"' EXIT
cat "$gen/alleles.tsv" > "$tmp/alleles.tsv"
tail -n+2 "$gen/rescue/alleles.tsv" >> "$tmp/alleles.tsv"
awk -F '\t' 'NR==FNR{if ($7=="STRICT") a[$1]=1; next} FNR==1||$1 in a' \
    "$gen/coords.tsv" "$gen/alleles.tsv" > "$tmp/strict.tsv"
run_period() {
    local name=$1 input=$2 search=$3
    shift 3
    python3 -B scripts/tevox_period.py --alleles "$input" --ultrashort "$search" \
        --library "$lib/library.fa" --exclude-refs "$lib/exclude.txt" \
        --families "$v/family/real/members.tsv" --output "$out/$name" "$@"
}
run_period trim "$b/a16/trim/alleles.tsv" "$v/profile/trim"
run_period real "$b/a16/ultra/raw/alleles.tsv" "$v/profile/real"
run_period recut "$b/a16/recut/alleles.tsv" "$v/profile/recut"
run_period strict "$tmp/strict.tsv" "$v/deep" --inspect G003165
run_period genome "$tmp/alleles.tsv" "$v/deep_all" --inspect G002427 --inspect G003165 --inspect G002961 --inspect G003120 --inspect G005603 --inspect G006043 --inspect G006058

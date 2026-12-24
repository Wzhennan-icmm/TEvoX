#!/bin/bash
# The 504 strict loci form a separate, complete screen. No selection on TE score.
set -euo pipefail
g=$1
lib=$2
fam=$3
out=$4
tmp=$(mktemp -d)
trap 'rm -f "$tmp/strict.tsv"; rmdir "$tmp"' EXIT
awk -F '\t' 'NR==FNR {if ($7=="STRICT") a[$1]=1; next} FNR==1 || $1 in a' "$g/coords.tsv" "$g/alleles.tsv" >"$tmp/strict.tsv"
make ultrashort-scan
python3 -B scripts/tevox_ultrashort.py --deep --alleles "$tmp/strict.tsv" \
   --library "$lib/library.fa" --exclude-refs "$lib/exclude.txt" \
   --families "$fam/members.tsv" --output "$out"

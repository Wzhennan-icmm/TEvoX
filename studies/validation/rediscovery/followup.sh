#!/usr/bin/env bash
# Separate unmasked mosaic screen, after the complete candidate search.
set -euo pipefail
v=$1
g=$2
lib=$3
h=$4
out=$5
tmp=$(mktemp -d)
trap 'rm -f "$tmp/alleles.tsv" "$tmp/veto.txt"; rmdir "$tmp"' EXIT
awk -F '\t' 'NR==FNR{if($30=="UNAUDITED"||($(NF-1)=="GEOMETRY_ONLY"&&$26==".")||$1=="G003165"||$1=="G006058"||$1=="G002427") a[$1]=1;next} FNR==1||$1 in a' "$v/ledger.tsv" "$g/alleles.tsv" > "$tmp/alleles.tsv"
awk -F '\t' '$3==1{print $1}' "$v/family/real/members.tsv" > "$tmp/veto.txt"
python3 -B scripts/tevox_mosaic.py --alleles "$tmp/alleles.tsv" --library "$lib" \
  --controls "$h" --exclude-refs "$tmp/veto.txt" --output "$out"

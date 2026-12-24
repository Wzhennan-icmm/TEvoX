#!/bin/bash
# Run from repository root, with unmodified source panels.
set -euo pipefail
b=$1   # parent of a16, a17
lib=$2 # tevox-purify output, or equivalent set with signed families
out=$3 # new
mkdir "$out"
make period-scan
bash studies/validation/rediscovery/profile_live.sh "$b/a16" "$lib" "$lib" "$out/profile"
g=$b/a17/genome
cat "$g/alleles.tsv" > "$out/genome.tsv"
tail -n +2 "$g/rescue/alleles.tsv" >> "$out/genome.tsv"
awk -F '\t' 'NR==FNR {if ($7=="STRICT") good[$1]=1; next} FNR==1 || ($1 in good)' \
  "$g/coords.tsv" "$out/genome.tsv" > "$out/strict.tsv"
opt=(--library "$lib/library.fa" --exclude-refs "$lib/exclude.txt" --families "$lib/members.tsv")
for p in trim recut real genome strict; do
    case "$p" in
      real) a=$b/a16/ultra/raw/alleles.tsv ;;
      trim|recut) a=$b/a16/$p/alleles.tsv ;;
      *) a=$out/$p.tsv
         python3 -B scripts/tevox_ultrashort.py --alleles "$a" "${opt[@]}" --deep --output "$out/profile/$p" ;;
    esac
    python3 -B scripts/tevox_period.py --alleles "$a" "${opt[@]}" \
      --ultrashort "$out/profile/$p" --output "$out/period/$p"
done

#!/usr/bin/env bash
set -euo pipefail
# Usage from source root: bash studies/validation/pangraph/seed_live.sh scratch newout
s=$(dirname "$0")
root=$1
out=$2
mkdir -p "$out/bundle"
c++ -O3 -std=c++17 -Wall -Wextra -Werror "$s/seed_scan.cpp" -o "$out/seed-scan"
echo -e 'species\ttermini\tduplications\tnonperiodic' > "$out/bundle/counts.tsv"
for sp in yakuba erecta; do
    if [[ $sp == yakuba ]]; then id=GCF_016746365.2; else id=GCF_003286155.1; fi
    echo -ne "$sp\t" >> "$out/bundle/counts.tsv"
    "$out/seed-scan" < "$root"/a9/genomes/"$id"*.fa 2>>"$out/bundle/counts.tsv" | gzip -n > "$out/bundle/$sp.tsv.gz"
done

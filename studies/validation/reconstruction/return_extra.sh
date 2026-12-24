#!/usr/bin/env bash
# Focused check after the left return to the old yakuba reference was ambiguous.
set -eu
dest=$1
models=$2
work=$3
mkdir "$dest"
awk '/^>/{keep=($0 ~ /^>U000824[|](kikkawai|suzukii|biarmipes)[|]/)}keep' "$work/return.fa" > "$dest/queries.fa"
test "$(grep -c '^>' "$dest/queries.fa")" = 6
for pair in yakGCA:GCA_047112585.1_ASM4711258v1 yakGCF:GCF_016746365.2_Prin_Dyak_Tai18E2_2.1 ereGCA:GCA_047116545.1_ASM4711654v1 ereGCF:GCF_003286155.1_DereRS2;do
    minimap2 -t1 -x asm20 -c -k15 -w10 -A2 -B3 -O6,24 -E2,1 -n4 -m50 -s100 -p0.4 -N20 \
        "$models/${pair#*:}.fna.gz" "$dest/queries.fa" > "$dest/${pair%:*}.paf"
    gzip -n "$dest/${pair%:*}.paf"
done

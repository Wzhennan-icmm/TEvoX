#!/usr/bin/env bash
# Use only queries from genomes other than the held-out target.
set -euo pipefail
fly=$1
queries=$2
out=$3
mkdir -p "$out"
for genome in dm6 droYak2 droEre1 droSec1 droSim1; do
    awk -v g="$genome" '/^>/ {n=split($1,x,"[.]"); keep=(x[n]!=g)} keep' "$queries" |
        minimap2 -x asm20 -k15 -w9 -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
          "$fly/$genome.fa" - 2>"$out/$genome.log" | gzip -1n >"$out/$genome.paf.gz"
done

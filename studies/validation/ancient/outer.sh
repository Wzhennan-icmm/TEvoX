#!/usr/bin/env bash
# Run from repository root. Inputs are alpha.9 polarity FASTAs, six old
# FASTAs, the two call tables and a new output directory.
set -euo pipefail
fly=$1
outer=$2
large=$3
short=$4
out=$5
mkdir "$out"
python3 -B studies/validation/ancient/crossings.py extract "$fly" "$out" "$large" "$short"
for name in droAna2 eugracilis takahashii ficusphila suzukii biarmipes elegans; do
    ref="$outer/$name.fa.gz"
    if [[ $name == droAna2 ]]; then ref="$fly/droAna2.fa"; fi
    minimap2 -x asm20 -k15 -w9 -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t2 "$ref" "$out/queries.fa" \
      2>"$out/$name.log" | gzip -1n >"$out/$name.paf.gz"
done

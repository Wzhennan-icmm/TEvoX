#!/usr/bin/env bash
# Audit from original FASTAs and compare with the prior component list.
set -euo pipefail
s=studies/validation/reconstruction
outer=$1
kikkawai=$2
previous=$3
dest=$4
mkdir "$dest"
out=$dest/bundle
mkdir "$out"
cp "$previous" "$out/alpha14.tsv"
for g in elegans kikkawai takahashii biarmipes santomea teissieri suzukii; do
    fasta="$outer/$g.fa.gz"
    if [[ "$g" == kikkawai ]]; then fasta="$kikkawai"; fi
    opts=()
    if [[ "$g" == elegans ]]; then opts+=(--emit-fasta); fi
    python3 -B scripts/tevox_alias.py --fasta "$fasta" --chromosomes "$s/alias_$g.txt" \
        "${opts[@]}" --output "$out/$g"
    if [[ "$g" == elegans ]]; then mv "$out/$g/assembly.fa.gz" "$dest/assembly.fa.gz"; fi
done
cmp "$out/alpha14.tsv" "$out/elegans/aliases.tsv"
python3 -B "$s/alias_control.py" "$out/control"
python3 -B "$s/alias_metrics.py" "$out"
gzip -dc "$dest/assembly.fa.gz" | sha256sum

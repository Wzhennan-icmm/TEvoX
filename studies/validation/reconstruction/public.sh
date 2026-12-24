#!/usr/bin/env bash
# Retrieve the three extra public assemblies and the dm6 genePred snapshot.
set -euo pipefail
s=studies/validation/reconstruction
out=$1
mkdir "$out"
while IFS=$'\t' read -r name accession biosample taxon level md5 hash url;do
    if [[ "$name" == genome_id ]]; then continue; fi
    dest="$out/$name.fa.gz"
    curl -fLSs --retry 2 "$url" -o "$dest"
    printf '%s  %s\n' "$hash" "$dest" | sha256sum -c -
done < "$s/assemblies.tsv"
file="$out/dm6.ncbiRefSeq.txt.gz"
curl -fLSs --retry 2 https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ncbiRefSeq.txt.gz -o "$file"
printf '%s  %s\n' f4eced587651bbfb41f34bc0b9a299416c74b1f8338b8a7763b19120253b0f7f "$file" | sha256sum -c -

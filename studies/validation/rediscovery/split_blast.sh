#!/usr/bin/env bash
set -euo pipefail
scratch=$1
d=$2
for db in bodies library excluded; do
    file="$d/$db.fa"
    if [[ $db == library ]]; then file="$scratch/a15/mosaic/raw3/library.fa"; fi
    if [[ $db == excluded ]]; then file="$scratch/a13/renew/excluded.fa"; fi
    for dust in yes no; do
        echo "Searching $db ($dust)"
        blastn -query "$d/bodies.fa" -subject "$file" -word_size 7 -dust "$dust" -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue 1e-5 -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length' -max_hsps 4 -max_target_seqs 50 | gzip -1n > "$d/$db.$dust.tsv.gz"
    done
done

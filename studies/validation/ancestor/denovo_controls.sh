#!/usr/bin/env bash
set -euo pipefail
queries=$1
db=$2
file=$3
for dust in yes no;do
    blastn -task blastn -query "$queries" -db "$db" -word_size 11 -dust "$dust" \
        -evalue 1e-8 -max_target_seqs 20 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length'
done | gzip -1n > "$file"

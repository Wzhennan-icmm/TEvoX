#!/usr/bin/env bash
set -euo pipefail
queries=$1
genomes=$2
folder=$3
mkdir "$folder"
for g in droYak2 droEre1; do
    blastn -task blastn -query "$queries" -subject "$genomes/$g.fa" -word_size 9 -dust yes \
        -evalue 1e-6 -max_target_seqs 10000 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq' | gzip -1n > "$folder/$g.gz"
done

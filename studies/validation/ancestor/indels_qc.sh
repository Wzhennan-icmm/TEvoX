#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
fly=$2
merged=$3
db=$4
python3 -B "$s/indels_pairs.py" "$d/bundle" "$d/bundle"
python3 -B "$s/indels_qc.py" "$d" "$fly" "$merged"
for dust in yes no; do
    blastn -task blastn -query "$d/input.fa" -db "$db" -word_size 11 -dust "$dust" \
        -evalue 1e-8 -max_target_seqs 20 -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length' > "$d/bundle/veto.$dust.tsv"
    wc -l "$d/bundle/veto.$dust.tsv"
done

#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
fly=$2
indel=$3
python3 -B "$s/denovo_sensitive.py" prepare "$d/bundle/overlap.tsv" "$indel" "$d/old" "$d/weak"
for g in droYak2 droEre1; do
    blastn -task blastn -query "$d/weak/bodies.fa" -subject "$fly/$g.fa" -word_size 7 -dust yes \
        -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue .01 -max_target_seqs 10000 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq' | gzip -1n > "$d/weak/$g.gz"
done
python3 -B "$s/denovo_sensitive.py" extract "$d/weak" "$d/weak" "$d/bundle/weak.tsv"

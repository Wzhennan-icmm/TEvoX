#!/usr/bin/env bash
set -euo pipefail
base=$1
work=$2
awk '{print ">"$1"\n"$2}' "$work/queries.txt" > "$work/body.fa"
for name in erecta ereGCA; do
    assembly=GCF_003286155
    if [[ $name = ereGCA ]]; then assembly=GCA_047116545; fi
    blastn -query "$work/body.fa" -subject "$base"/a9/genomes/"$assembly"*.fa \
        -task blastn -word_size 9 -dust no -reward 1 -penalty -2 -gapopen 2 \
        -gapextend 2 -evalue 0.01 -max_target_seqs 100000 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send length nident gaps evalue bitscore' \
        | gzip -n > "$work/bundle/$name.gapped.tsv.gz"
done

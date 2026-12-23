#!/usr/bin/env bash
# Run after the chromosome scan and the dual-exclusion database preparation.
set -euo pipefail
d=$1
g=$2
fly=$3
lib=$4
s=studies/validation/multihop
python3 -B "$s/renew_queries.py" "$d" "$g"
map_target() {
    local genome=$1 query
    for query in joined full; do
        minimap2 -x asm20 -k13 -w7 -m35 -n3 -s40 -p0.4 -N20 -t1 -c --eqx \
            "$fly/$genome.fa" "$d/$query.fa" 2>"$d/$genome.$query.log" | gzip -1n > "$d/$genome.$query.paf.gz"
    done
}
pids=()
for genome in dm6 droSim1 droSec1; do
    map_target "$genome" &
    pids+=("$!")
done
blastn -task blastn -query "$d/bodies.fa" -db "$d/controls" -word_size 11 -dust yes \
    -evalue 1e-8 -max_target_seqs 20 -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length' > "$d/dual.yes.tsv"
for pid in "${pids[@]}"; do wait "$pid"; done
mkdir "$d/splits"
python3 -B "$s/renew_split.py" "$d"
for i in 0 1 2;do
    blastn -task blastn -query "$d/splits/$i.fa" -db "$d/controls" -word_size 11 -dust no \
        -evalue 1e-8 -max_target_seqs 20 -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length' > "$d/splits/$i.out" &
    pids[i]=$!
done
blastn -task blastn -query "$d/bodies.fa" -db "$lib/db" -word_size 7 -dust yes \
    -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue 10 -max_target_seqs 10000 \
    -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq' > "$d/library.raw"
python3 -B scripts/tevox_relic.py --pairs "$d/pairs.tsv" --blast "$d/library.raw" --exclude-refs "$d/excluded.txt" --output "$d/leads"
for pid in "${pids[@]}"; do wait "$pid";done
cat "$d"/splits/{0,1,2}.out > "$d/dual.no.tsv"

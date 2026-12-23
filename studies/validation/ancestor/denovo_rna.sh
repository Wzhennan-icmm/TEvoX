#!/usr/bin/env bash
set -euo pipefail
s=studies/validation/ancestor
d=$1
fly=$2
assemblies=$3
db=$4
controls=$5
indel=$6
v="$d/bundle"
mkdir "$d/host"
python3 -B "$s/denovo_rna.py" prepare "$v" "$fly" "$assemblies" "$d/host"
cat "$d"/{extra,network}-out/consensus.fa > "$d/host/consensus.fa"
cat "$indel/all/bodies.fa" "$d/long/bodies.fa" "$d/old/bodies.fa" > "$d/host/gaps.fa"
compare() {
    local mode=$1 dust=yes
    if [ "$mode" = control ]; then dust=no;fi
    shift
    blastn -task blastn -word_size 7 -dust "$dust" -evalue 1e-8 -max_target_seqs 10000 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length slen' \
        "$@" > "$v/$mode.blast.tsv"
}
compare rna -query "$d/host/review.fa" -subject "$d/host/rna.fa"
compare library -query "$d/host/review.fa" -db "$db"
compare control -query "$d/host/review.fa" -db "$controls"
compare gaps -query "$d/host/gaps.fa" -subject "$d/host/consensus.fa"
python3 -B "$s/denovo_rna.py" summarize "$v" "$v"

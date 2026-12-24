#!/usr/bin/env bash
set -euo pipefail
scratch=$1
d=$2
script=$(dirname "$0")
python3 -B "$script/split_windows.py" "$scratch" "$d"
for pair in control:marina_copies control:outer win:outer win:win outer:outer; do
    q=${pair%:*}
    db=${pair#*:}
    blastn -query "$d/$q.fa" -subject "$d/$db.fa" -word_size 7 -dust yes -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue 1e-5 -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length' -max_hsps 8 -max_target_seqs 1000 | gzip -1n > "$d/$q.$db.tsv.gz"
done

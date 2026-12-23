#!/usr/bin/env bash
# Regeneration from the assembled FASTA panel and seven EQX primary alignments.
set -euo pipefail
s=studies/validation/ancestor
d=$1
fly=$2
outer=$3
merged=$4
db=$5
mkdir "$d"
bash "$s/indels_scan.sh" "$d" "$fly"
bash "$s/indels_extend.sh" "$d" "$fly"
for raw in "$d" "$d/long"; do
    bash "$s/indels_qc.sh" "$raw" "$fly" "$merged" "$db"
    python3 -B "$s/indels_filter.py" "$raw/bundle" "$raw/bundle" "$raw"
done
v="$d/bundle"
cp -R "$d/long/bundle" "$v/long"
python3 -B "$s/indels_motifs.py" "$v" "$fly" "$outer"
python3 -B "$s/indels_motifs.py" "$v" "$v"
bash "$s/indels_map.sh" "$d" "$fly" "$outer"
python3 -B "$s/indels_outgroups.py" "$v" "$v"
c++ -std=c++17 -O3 -Wall -Wextra -Werror "$s/indels_alias.cpp" -o "$d/alias"
gzip -dc "$outer/elegans.fa.gz" | "$d/alias" > "$v/elegans_alias.tsv"
gzip -dc "$outer/elegans.fa.gz" | "$d/alias" --mask-ambiguity > "$v/elegans_masked.tsv"
python3 -B "$s/indels_audit.py" "$v"

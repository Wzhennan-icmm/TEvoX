#!/usr/bin/env bash
set -euo pipefail
v=$1
w=$2
shift 2
mkdir "$w"
awk -F'\t' 'NR==FNR {if ($7=="droEre1,droYak2") ids[$1]=1; next}
    FNR==1 || $1 in ids' "$v/trees/both_strict/fit/loci.tsv" "$v/inputs/short.tsv" > "$w/markers.tsv"
[[ $(tail -n+2 "$w/markers.tsv" | cut -f1 | sort -u | wc -l) == 17 ]]
common=(--templates "$w/markers.tsv" --templates "$v/indels/templates.tsv")
fw=()
rv=()
if [[ $# == 0 ]]; then
    for g in yakGCA yakGCF ereGCA ereGCF santomea orena teissieri; do
        fw+=(--paf "$g=$v/carriers/forward/$g.k15.paf")
    done
    rv+=(--replay "$v/carriers/return")
else
    for g in dm6 droEre1 droYak2 droSec1 droSim1; do
        fw+=(--source "$g=$1/$g.fa")
        rv+=(--fasta "$g=$1/$g.fa")
    done
    targets=("yakGCA=$3/GCA_047112585.1_ASM4711258v1.fna.gz"
             "ereGCA=$3/GCA_047116545.1_ASM4711654v1.fna.gz"
             "yakGCF=$3/GCF_016746365.2_Prin_Dyak_Tai18E2_2.1.fna.gz"
             "ereGCF=$3/GCF_003286155.1_DereRS2.fna.gz")
    for g in santomea orena teissieri; do targets+=("$g=$2/$g.fa.gz"); done
    for t in "${targets[@]}"; do fw+=(--target "$t"); rv+=(--fasta "$t"); done
fi
python3 -B scripts/tevox_locate.py "${common[@]}" "${fw[@]}" --threads 1 --output "$w/forward"
python3 -B scripts/tevox_reciprocal.py "${common[@]}" --calls "$w/forward/calls.tsv" "${rv[@]}" --jobs 1 --output "$w/return"
cat "$w/return/summary.tsv"

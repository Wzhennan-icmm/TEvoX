#!/usr/bin/env bash
set -euo pipefail
v=$1
work=$2
mode=$3
shift 3
base=("$v/inputs")
args=(--templates "$base/short.tsv" --templates "$base/long.tsv"
  --groups "$base/groups.tsv" --bridges "$base/seed.tsv")
case "$mode" in
    chain) args+=(--stage ficusphila,takahashii --direct "ficusphila=$base/ficusphila.paf.gz"
        --direct "takahashii=$base/takahashii.paf.gz") ;;
    shallow) ;;
    *) exit 2 ;;
esac
args+=(--stage droAna2,elegans --direct "droAna2=$base/droAna2.paf.gz"
    --direct "droAna2=$base/sensitive.paf.gz" --direct "elegans=$base/elegans.paf.gz"
    --mask "droAna2=$base/droAna2.bed")
if [[ $# == 0 ]]; then
    args+=(--replay "$v/$mode")
else
    for g in dm6 droAna2 droEre1 droSec1 droSim1 droYak2; do args+=(--fasta "$g=$1/$g.fa");done
    for g in elegans eugracilis takahashii ficusphila biarmipes suzukii; do args+=(--fasta "$g=$2/$g.fa.gz");done
fi
python3 -B scripts/tevox_multihop.py "${args[@]}" --jobs 2 --output "$work/$mode"

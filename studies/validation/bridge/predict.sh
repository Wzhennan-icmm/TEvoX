#!/usr/bin/env bash
# Run all routes without reading simulation labels.
set -euo pipefail
in=$1
out=$2
extra=()
if [[ $# -eq 3 ]]; then
    v=$3
    extra=(--templates "$v/baseline/short/calls.tsv" --templates "$v/baseline/indels/calls.tsv"
           --mask "droAna2=$v/masks/droAna2.bed")
    direct=(--direct "droAna2=$v/baseline/panel/droAna2.paf.gz" --direct "droAna2=$v/baseline/outer/droAna2.paf.gz"
            --direct "elegans=$v/baseline/panel/elegans.paf.gz")
    via=(--via "droAna2=$in/droAna2.paf.gz" --via "elegans=$in/elegans.paf.gz")
else
    extra=(--templates "$in/templates.tsv")
    direct=(--direct "droAna2=$in/direct.k15.paf.gz" --direct "droAna2=$in/direct.k11.paf.gz")
    via=(--via "droAna2=$in/bridge.k11.paf.gz")
fi
via+=(--bridges "$in/bridges.tsv" --groups "$in/groups.tsv")
program=(python3 -B scripts/tevox_bridge.py "${extra[@]}")
"${program[@]}" "${via[@]}" --output "$out/bridge_only"
"${program[@]}" "${direct[@]}" "${via[@]}" --output "$out/new"
"${program[@]}" "${direct[@]}" --output "$out/direct"

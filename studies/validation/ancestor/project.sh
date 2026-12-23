#!/usr/bin/env bash
# Refit the two original stages independently plus the newly screened long alleles.
set -euo pipefail
v=$1
dest=$2
mode=$3
shift 3
d=$v/inputs
common=(--groups "$d/groups.tsv")
far=(--target droAna2 --target elegans --mask "droAna2=$d/droAna2.bed")
original=(--templates "$d/short.tsv" --templates "$d/long.tsv" --run "$v/chain")
case "$mode" in
    middle) common+=("${original[@]}" --stage 1 --target ficusphila --target takahashii) ;;
    real) common+=("${original[@]}" --stage 2 "${far[@]}") ;;
    long)
        python3 -B studies/validation/ancestor/input_stage.py "$v/indels" "$dest/single"
        common+=(--templates "$v/indels/templates.tsv" --run "$dest/single" --stage 1 "${far[@]}") ;;
    alternate)
        python3 -B studies/validation/ancestor/alternate.py adapt "$v/chain" "$dest/single" "$dest/altbase"
        common+=(--templates "$d/short.tsv" --templates "$d/long.tsv" --templates "$v/indels/templates.tsv"
                 --run "$dest/altbase" --stage 2 --target elegans) ;;
    *) exit 2 ;;
esac
if [[ $# == 0 ]]; then
    common+=(--replay "$v/$mode")
else
    for g in dm6 droAna2 droEre1 droSec1 droSim1 droYak2;do common+=(--fasta "$g=$1/$g.fa");done
    for g in elegans eugracilis takahashii ficusphila biarmipes suzukii;do
        if [[ "$mode" == alternate && "$g" == elegans ]];then
            python3 -B studies/validation/ancestor/alternate.py reduced "$2/elegans.fa.gz" "$v/aliases.tsv" "$dest/dedup.fa.gz"
            common+=(--fasta "elegans=$dest/dedup.fa.gz")
        else
            common+=(--fasta "$g=$2/$g.fa.gz")
        fi
    done
fi
python3 -B scripts/tevox_ancestor.py "${common[@]}" --jobs 2 --output "$dest/$mode"

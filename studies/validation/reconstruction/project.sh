#!/usr/bin/env bash
# Unseen assemblies or the original elegans assembly with certified aliases omitted.
set -euo pipefail
s=studies/validation/reconstruction
v=$1
dest=$2
mode=$3
shift 3
args=(--templates "$v/inputs/short.tsv" --templates "$v/inputs/long.tsv"
      --templates "$v/indels/templates.tsv" --groups "$s/groups.tsv" --stage 2)
case "$mode" in
    new) args+=(--run "$v/chain" --unseen-targets --target elegans2 --target kikkawai --target rhopaloa) ;;
    canonical)
        python3 -B studies/validation/ancestor/input_stage.py "$v/indels" "$dest/single"
        python3 -B studies/validation/ancestor/alternate.py adapt "$v/chain" "$dest/single" "$dest/altbase"
        args+=(--run "$dest/altbase" --target elegans) ;;
    *) exit 2 ;;
esac
if [[ $# == 0 ]]; then
    args+=(--replay "$v/$mode")
else
    for g in dm6 droEre1 droSec1 droSim1 droYak2;do args+=(--fasta "$g=$1/$g.fa");done
    for g in eugracilis takahashii ficusphila biarmipes suzukii;do args+=(--fasta "$g=$2/$g.fa.gz");done
    if [[ "$mode" == new ]];then
        for g in elegans2 rhopaloa kikkawai;do args+=(--fasta "$g=$3/$g.fa.gz");done
    else
        args+=(--fasta "elegans=$3")
    fi
fi
python3 -B scripts/tevox_ancestor.py "${args[@]}" --jobs 1 --output "$dest/$mode"

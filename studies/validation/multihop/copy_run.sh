#!/usr/bin/env bash
# From a prepared alpha.12 TE archive, old fly FASTAs, four new assemblies,
# and the unfiltered Gebert annotations + cross-species PAF.
set -euo pipefail
prior=$1
fly=$2
genomes=$3
renew=$4
out=$5
s=studies/validation/multihop
python3 -B "$s/copy_panel.py" "$prior" "$out"
for id in GCA_047112585 GCA_047116545 GCF_016746365 GCF_003286155; do
    case "$id" in
        GCA_047112585|GCF_016746365) g=droYak2 ;;
        *) g=droEre1 ;;
    esac
    python3 -B scripts/tevox_copy.py --bed "$out/$g.bed" --source "$fly/$g.fa" \
        --target "$genomes/$id".*.fa --output "$out/$id" --threads 1
done
python3 -B "$s/copy_summary.py" "$out" "$out" --previous "$prior/assembly"
python3 -B "$s/copy_challenge.py" "$out/controls" "$out" --generate
python3 -B "$s/copy_host.py" "$out" "$out" --source "$renew"

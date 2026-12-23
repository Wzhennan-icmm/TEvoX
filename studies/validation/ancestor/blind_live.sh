#!/usr/bin/env bash
# Rebuild panels, the previous calls, the two prediction arms, and scoring.
# Run at the source root with minimap2 in PATH and a compiled ancestor aligner.
set -euo pipefail
s=studies/validation/ancestor
prior=studies/validation/multihop
root=$1
aligner=$2
mkdir "$root"
cp "$s/blind-frozen.sha256" "$root/frozen.sha256"
for panel in A B C D E; do
    data="$root/$panel"
    case $panel in
        E) bash "$s/blind_setup.sh" "$data" ;;
        *)
            if [[ $panel == D ]]; then
                bash "$prior/blind_d.sh" "$data"
            else
                bash "$prior/blind_map.sh" "$data" "$panel"
            fi
            bash "$prior/blind_predict.sh" "$data" "$data"
            ;;
    esac
    python3 -B scripts/tevox_relay.py --run "$data/multi" --groups "$data/groups.tsv" --output "$data/relay"
    for arm in prediction tip; do
        bash "$s/blind_predict.sh" "$data" "$data/$arm" "$aligner" "$arm"
    done
    python3 -B "$s/blind_latent.py" "$panel" "$data" "$data/latent.tsv.gz"
done
python3 -B "$s/blind_archive.py" "$root" "$root/compact"

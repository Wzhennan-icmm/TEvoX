#!/usr/bin/env bash
# Re-score the assembly measurements. Only synthetic DNA is reconstructed.
set -euo pipefail
s=studies/validation/reconstruction
bundle=$1
out=$2
mkdir "$out"
for g in elegans kikkawai takahashii biarmipes santomea teissieri suzukii; do
    python3 -B scripts/tevox_alias.py --replay "$bundle/$g" --output "$out/$g"
    diff -qr "$bundle/$g" "$out/$g"
done
cmp "$bundle/alpha14.tsv" "$out/elegans/aliases.tsv"
python3 -B "$s/alias_control.py" "$out/control"
diff -qr "$bundle/control" "$out/control"
python3 -B "$s/alias_metrics.py" "$out"
cmp "$bundle/summary.tsv" "$out/summary.tsv"
echo 'Assembly component decisions, prior comparison and synthetic positions reproduced'

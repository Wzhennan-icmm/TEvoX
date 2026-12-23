#!/usr/bin/env bash
# Recompute chains, collision filters, host calls and challenge metrics.
set -euo pipefail
data=$1
out=$2
s=studies/validation/multihop
mkdir -p "$(dirname "$out")"
mkdir "$out"
python3 -B "$s/copy_summary.py" "$data" "$out" --replay
python3 -B "$s/copy_challenge.py" "$data/controls" "$out"
python3 -B "$s/copy_host.py" "$data" "$out"
for table in pairs summary challenge host; do
    cmp "$out/$table.tsv" "$data/$table.tsv"
done
echo 'Copy checks reproduced'

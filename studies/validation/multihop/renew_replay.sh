#!/usr/bin/env bash
set -euo pipefail
d=$1
w=$2
s=studies/validation/multihop
mkdir "$w"
python3 -B "$s/renew_overlap.py" "$d" "$w/other.tsv"
cmp "$d/other.tsv" "$w/other.tsv"
python3 -B scripts/tevox_relic.py --pairs "$d/pairs.tsv" --hsps "$d/leads/hsps.tsv" \
    --exclude-refs "$d/excluded.txt" --output "$w/leads"
diff -qr "$d/leads" "$w/leads"
python3 -B "$s/renew_score.py" "$d" "$w/fit"
diff -qr "$d/fit" "$w/fit"
echo "Chromosome-wide family and junction decisions reproduced"

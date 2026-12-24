#!/usr/bin/env bash
# All local alignments and library metadata are stored without nucleotide sequences.
set -euo pipefail
s=studies/validation/rediscovery
v=$1
d=$2
mkdir "$d"
for arm in real sim; do
    python3 -B scripts/tevox_families.py --replay "$v/$arm" --output "$d/$arm"
    diff -qr "$v/$arm" "$d/$arm"
done
cp "$v/truth.tsv" "$d/"
python3 -B "$s/family_sim.py" score "$d/truth.tsv" "$d/sim" "$d"
python3 -B "$s/family_audit.py" "$d/real" "$d"
for name in family-performance family-metrics fragment-contacts;do
    cmp "$d/$name.tsv" "$v/$name.tsv"
done

#!/usr/bin/env bash
# Input order: complete reference FASTA, exclusion list, curated GFF, new output directory.
set -euo pipefail
s=studies/validation/rediscovery
d=$4
mkdir "$d"
python3 -B scripts/tevox_families.py --library "$1" --exclude-refs "$2" --curated-gff "$3" --output "$d/real"
python3 -B "$s/family_sim.py" generate "$d/raw"
python3 -B scripts/tevox_families.py --library "$d/raw/library.fa" --exclude-refs "$d/raw/exclude.txt" --output "$d/sim"
cp "$d/raw/truth.tsv" "$d/truth.tsv"
python3 -B "$s/family_sim.py" score "$d/truth.tsv" "$d/sim" "$d"
python3 -B "$s/family_audit.py" "$d/real" "$d"

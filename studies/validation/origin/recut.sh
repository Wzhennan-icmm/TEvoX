#!/bin/bash
set -euo pipefail
s=studies/validation/origin
d=$1
lib=$2
python3 -B "$s/recut.py" prepare "$d/splice" "$d/models" "$3" "$4" "$5" "$6" "$d/recut"
python3 -B "$s/recut.py" score "$d/recut" "$d/recut"
args=(--alleles "$d/recut/alleles.tsv" --library "$lib/library.fa" --exclude-refs "$lib/exclude.txt")
python3 -B scripts/tevox_mosaic.py "${args[@]}" --controls "$7" --output "$d/recut/audit"
python3 -B scripts/tevox_ultrashort.py "${args[@]}" --audit "$d/recut/audit/summary.tsv" --output "$d/recut/search"

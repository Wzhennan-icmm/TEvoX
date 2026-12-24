#!/bin/bash
set -euo pipefail
s=studies/validation/origin
d="$1"
lib="$2"
python3 -B "$s/truncate.py" prepare "$3" "$d"
args=(--alleles "$d/alleles.tsv" --library "$lib/library.fa" --exclude-refs "$lib/exclude.txt")
python3 -B scripts/tevox_mosaic.py "${args[@]}" --controls "$4" --output "$d/audit"
for m in joint single;do
    if [[ $m == single ]]; then args+=(--single); fi
    python3 -B scripts/tevox_ultrashort.py "${args[@]}" --audit "$d/audit/summary.tsv" --output "$d/$m"
done
python3 -B "$s/truncate.py" annotate "$3" "$5" "$d"
python3 -B "$s/truncate.py" score "$d" "$d"
